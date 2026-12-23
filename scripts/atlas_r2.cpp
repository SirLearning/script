// WAPAtlas pairwise LD kernel.
//
// Fixed CLI:
//   atlas_r2 PREFIX CHROM LENGTH_BP OUTPUT_DIR THREADS [START_BP END_BP]
//
// The input is a sorted, single-refchr, SNP-major PLINK BED/BIM/FAM prefix.
// The kernel writes one binary LD file for each nested representative layer
// (all markers plus 1kb, 5kb, 50kb and 100kb representatives) and one 1Mb
// density TSV for the chromosome. Pairwise r2 values use unphased hardcall
// dosages (0/1/2), pairwise-complete samples, and missing for zero variance.
//
// The LD files are little endian:
//   uint32 n
//   uint32 positions[n]                  sorted, 1-based reference coordinates
//   float64 offsets[n+1]                 cumulative value offsets, offsets[0] = 0
//   uint8 values[offsets[n]]             row-wise upper triangle, j > i
// Each row contains every later marker within the layer's inclusive maximum
// distance, even when that crosses an internal processing tile. Values are
// round(r2 * 254) and 255 means missing. Offsets are float64 so the format
// remains usable when the values block is larger than 4 GB.

#include <algorithm>
#include <array>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <vector>

#include <omp.h>

namespace {

namespace fs = std::filesystem;

constexpr uint64_t kMb = 1000000ULL;
constexpr uint64_t kDensityMin = 50000ULL;
constexpr uint64_t kDensityMax = 100000ULL;
constexpr uint64_t kTileValues = 16ULL * 1024ULL * 1024ULL;
constexpr char kBedSnpMajorMagic[3] = {0x6c, 0x1b, 0x01};

struct LayerSpec {
  uint32_t step;
  uint64_t max_distance;
  const char* suffix;
};

constexpr std::array<LayerSpec, 5> kLayers = {{
    {0, 100000ULL, "0"},
    {1000, 100000ULL, "1000"},
    {5000, 1000000ULL, "5000"},
    {50000, 10000000ULL, "50000"},
    {100000, 100000000ULL, "100000"},
}};

struct FileCloser {
  void operator()(FILE* file) const {
    if (file != nullptr) {
      std::fclose(file);
    }
  }
};

using FilePtr = std::unique_ptr<FILE, FileCloser>;

[[noreturn]] void fail(const std::string& message) {
  throw std::runtime_error(message);
}

std::string errno_message() {
  return std::string(std::strerror(errno));
}

FilePtr open_exclusive(const fs::path& path, const char* mode) {
  const int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0644);
  if (fd < 0) {
    fail("cannot create " + path.string() + " without overwriting: " +
         errno_message());
  }
  FILE* file = ::fdopen(fd, mode);
  if (file == nullptr) {
    const int saved = errno;
    ::close(fd);
    errno = saved;
    fail("cannot open " + path.string() + ": " + errno_message());
  }
  return FilePtr(file);
}

FilePtr open_input(const fs::path& path) {
  FILE* file = std::fopen(path.c_str(), "rb");
  if (file == nullptr) {
    fail("cannot read " + path.string() + ": " + errno_message());
  }
  return FilePtr(file);
}

void write_bytes(FILE* file, const void* data, size_t size,
                 const fs::path& path) {
  if (size == 0) {
    return;
  }
  if (std::fwrite(data, 1, size, file) != size) {
    fail("write failed for " + path.string() + ": " + errno_message());
  }
}

void put_u32_le(uint8_t* dst, uint32_t value) {
  dst[0] = static_cast<uint8_t>(value & 0xffU);
  dst[1] = static_cast<uint8_t>((value >> 8U) & 0xffU);
  dst[2] = static_cast<uint8_t>((value >> 16U) & 0xffU);
  dst[3] = static_cast<uint8_t>((value >> 24U) & 0xffU);
}

void put_u64_le(uint8_t* dst, uint64_t value) {
  for (int index = 0; index < 8; ++index) {
    dst[index] = static_cast<uint8_t>((value >> (8 * index)) & 0xffU);
  }
}

void write_u32_le(FILE* file, uint32_t value, const fs::path& path) {
  uint8_t bytes[4];
  put_u32_le(bytes, value);
  write_bytes(file, bytes, sizeof(bytes), path);
}

void write_positions_le(FILE* file, const std::vector<uint32_t>& values,
                        const fs::path& path) {
  constexpr size_t kBatch = 1U << 20;
  std::vector<uint8_t> buffer(kBatch * 4U);
  for (size_t offset = 0; offset < values.size(); offset += kBatch) {
    const size_t count = std::min(kBatch, values.size() - offset);
    for (size_t index = 0; index < count; ++index) {
      put_u32_le(buffer.data() + 4U * index, values[offset + index]);
    }
    write_bytes(file, buffer.data(), 4U * count, path);
  }
}

void write_offsets_le(FILE* file, const std::vector<uint64_t>& offsets,
                      const fs::path& path) {
  static_assert(sizeof(double) == 8,
                "float64 offset encoding requires an 8-byte double");
  constexpr size_t kBatch = 1U << 20;
  std::vector<uint8_t> buffer(kBatch * 8U);
  for (size_t offset = 0; offset < offsets.size(); offset += kBatch) {
    const size_t count = std::min(kBatch, offsets.size() - offset);
    for (size_t index = 0; index < count; ++index) {
      const double value = static_cast<double>(offsets[offset + index]);
      uint64_t bits = 0;
      std::memcpy(&bits, &value, sizeof(bits));
      put_u64_le(buffer.data() + 8U * index, bits);
    }
    write_bytes(file, buffer.data(), 8U * count, path);
  }
}

uint64_t parse_cli_uint(const char* text, const char* name, uint64_t minimum,
                        uint64_t maximum) {
  if (text == nullptr || *text == '\0') {
    fail(std::string("invalid ") + name + ": empty value");
  }
  for (const char* cursor = text; *cursor != '\0'; ++cursor) {
    if (*cursor < '0' || *cursor > '9') {
      fail(std::string("invalid ") + name + ": " + text);
    }
  }
  errno = 0;
  char* end = nullptr;
  const unsigned long long value = std::strtoull(text, &end, 10);
  if (errno != 0 || end == text || *end != '\0') {
    fail(std::string("invalid ") + name + ": " + text);
  }
  if (value < minimum || value > maximum) {
    fail(std::string(name) + " is outside the allowed range: " + text);
  }
  return static_cast<uint64_t>(value);
}

uint64_t count_fam_samples(const fs::path& path) {
  std::ifstream input(path);
  if (!input) {
    fail("cannot read " + path.string());
  }
  uint64_t samples = 0;
  std::string line;
  while (std::getline(input, line)) {
    bool has_token = false;
    for (const char ch : line) {
      if (!std::isspace(static_cast<unsigned char>(ch))) {
        has_token = true;
        break;
      }
    }
    if (has_token) {
      ++samples;
    }
  }
  if (input.bad()) {
    fail("read failed for " + path.string());
  }
  if (samples == 0) {
    fail("FAM has no samples: " + path.string());
  }
  if (samples > std::numeric_limits<uint32_t>::max()) {
    fail("FAM sample count exceeds the uint32 BED model: " + path.string());
  }
  return samples;
}

bool next_token(const char*& cursor, const char* end, const char*& token,
                size_t& length) {
  while (cursor < end &&
         std::isspace(static_cast<unsigned char>(*cursor)) != 0) {
    ++cursor;
  }
  if (cursor == end) {
    return false;
  }
  token = cursor;
  while (cursor < end &&
         std::isspace(static_cast<unsigned char>(*cursor)) == 0) {
    ++cursor;
  }
  length = static_cast<size_t>(cursor - token);
  return true;
}

uint64_t parse_token_uint(const char* token, size_t length, uint64_t line_no,
                          const fs::path& path) {
  if (length == 0) {
    fail("empty BIM position at " + path.string() + ":" +
         std::to_string(line_no));
  }
  uint64_t value = 0;
  for (size_t index = 0; index < length; ++index) {
    const char ch = token[index];
    if (ch < '0' || ch > '9') {
      fail("non-numeric BIM position at " + path.string() + ":" +
           std::to_string(line_no));
    }
    const uint64_t digit = static_cast<uint64_t>(ch - '0');
    if (value > (std::numeric_limits<uint64_t>::max() - digit) / 10ULL) {
      fail("BIM position overflow at " + path.string() + ":" +
           std::to_string(line_no));
    }
    value = value * 10ULL + digit;
  }
  return value;
}

std::vector<uint32_t> read_bim_positions(const fs::path& path,
                                         const std::string& chrom,
                                         uint64_t length) {
  std::ifstream input(path);
  if (!input) {
    fail("cannot read " + path.string());
  }
  std::vector<uint32_t> positions;
  std::string line;
  uint64_t line_no = 0;
  uint64_t previous = 0;
  while (std::getline(input, line)) {
    ++line_no;
    const char* cursor = line.data();
    const char* end = cursor + line.size();
    const char* token = nullptr;
    size_t token_length = 0;

    if (!next_token(cursor, end, token, token_length)) {
      fail("blank BIM line at " + path.string() + ":" +
           std::to_string(line_no));
    }
    if (std::string_view(token, token_length) != chrom) {
      fail("BIM chromosome does not match CHROM at " + path.string() + ":" +
           std::to_string(line_no));
    }
    if (!next_token(cursor, end, token, token_length)) {
      fail("missing BIM SNP id at " + path.string() + ":" +
           std::to_string(line_no));
    }
    if (!next_token(cursor, end, token, token_length)) {
      fail("missing BIM cM column at " + path.string() + ":" +
           std::to_string(line_no));
    }
    if (!next_token(cursor, end, token, token_length)) {
      fail("missing BIM position at " + path.string() + ":" +
           std::to_string(line_no));
    }
    const uint64_t position =
        parse_token_uint(token, token_length, line_no, path);
    if (position == 0 || position > length ||
        position > std::numeric_limits<uint32_t>::max()) {
      fail("BIM position is outside the chromosome at " + path.string() + ":" +
           std::to_string(line_no));
    }
    if (line_no > 1 && position <= previous) {
      fail("BIM positions must be strictly increasing and unique at " +
           path.string() + ":" + std::to_string(line_no));
    }
    previous = position;
    positions.push_back(static_cast<uint32_t>(position));
  }
  if (input.bad()) {
    fail("read failed for " + path.string());
  }
  if (positions.empty()) {
    fail("BIM has no markers: " + path.string());
  }
  return positions;
}

struct DecodeLut {
  std::array<uint8_t, 256> high{};
  std::array<uint8_t, 256> low{};
};

const DecodeLut& decode_lut() {
  static const DecodeLut lut = [] {
    DecodeLut table;
    for (int value = 0; value < 256; ++value) {
      uint8_t high = 0;
      uint8_t low = 0;
      for (int sample = 0; sample < 4; ++sample) {
        const int code = (value >> (2 * sample)) & 3;
        const unsigned bit = 1U << sample;
        switch (code) {
          case 0:
            // PLINK homozygous A1 -> dosage 0.
            break;
          case 1:
            // PLINK missing -> both internal bitplanes set.
            high |= static_cast<uint8_t>(bit);
            low |= static_cast<uint8_t>(bit);
            break;
          case 2:
            // PLINK heterozygous -> dosage 1.
            low |= static_cast<uint8_t>(bit);
            break;
          case 3:
            // PLINK homozygous A2 -> dosage 2.
            high |= static_cast<uint8_t>(bit);
            break;
          default:
            break;
        }
      }
      table.high[value] = high;
      table.low[value] = low;
    }
    return table;
  }();
  return lut;
}

struct Dataset {
  size_t sample_count = 0;
  size_t words = 0;
  uint64_t last_mask = 0;
  size_t marker_count = 0;
  std::vector<uint32_t> positions;
  std::vector<uint64_t> called;
  std::vector<uint64_t> alt_alleles;
  std::vector<uint64_t> high;
  std::vector<uint64_t> low;
};

Dataset read_dataset(const fs::path& prefix, const std::string& chrom,
                     uint64_t length) {
  const fs::path bed_path(prefix.string() + ".bed");
  const fs::path bim_path(prefix.string() + ".bim");
  const fs::path fam_path(prefix.string() + ".fam");

  std::error_code status_error;
  for (const fs::path& path : {bed_path, bim_path, fam_path}) {
    if (!fs::is_regular_file(path, status_error)) {
      fail("missing input file: " + path.string());
    }
  }

  Dataset data;
  data.sample_count = static_cast<size_t>(count_fam_samples(fam_path));
  data.positions = read_bim_positions(bim_path, chrom, length);
  data.marker_count = data.positions.size();
  if (data.marker_count > std::numeric_limits<uint32_t>::max()) {
    fail("marker count exceeds the uint32 LD header limit");
  }

  data.words = (data.sample_count + 63U) / 64U;
  const size_t remainder = data.sample_count % 64U;
  data.last_mask =
      remainder == 0 ? std::numeric_limits<uint64_t>::max()
                     : ((uint64_t{1} << remainder) - 1ULL);
  const uint64_t bytes_per_sample = (data.sample_count + 3U) / 4U;

  if (data.marker_count != 0 &&
      data.words > std::numeric_limits<size_t>::max() / data.marker_count) {
    fail("bitplane allocation size overflow");
  }
  const size_t total_words = data.marker_count * data.words;
  data.high.assign(total_words, 0ULL);
  data.low.assign(total_words, 0ULL);
  data.called.assign(data.marker_count, 0ULL);
  data.alt_alleles.assign(data.marker_count, 0ULL);

  FilePtr bed = open_input(bed_path);
  uint8_t magic[3];
  if (std::fread(magic, 1, sizeof(magic), bed.get()) != sizeof(magic)) {
    fail("cannot read BED magic bytes: " + bed_path.string());
  }
  if (std::memcmp(magic, kBedSnpMajorMagic, sizeof(magic)) != 0) {
    fail("BED is not SNP-major PLINK format: " + bed_path.string());
  }

  const uint64_t expected_size =
      3ULL + static_cast<uint64_t>(data.marker_count) * bytes_per_sample;
  const uint64_t actual_size = fs::file_size(bed_path, status_error);
  if (status_error) {
    fail("cannot stat BED file: " + bed_path.string());
  }
  if (actual_size != expected_size) {
    fail("BED size " + std::to_string(actual_size) +
         " does not match FAM/BIM size " + std::to_string(expected_size) +
         ": " + bed_path.string());
  }

  constexpr uint64_t kTargetChunkBytes = 32ULL * 1024ULL * 1024ULL;
  size_t chunk_markers =
      static_cast<size_t>(std::max<uint64_t>(1ULL,
                                             kTargetChunkBytes /
                                                 bytes_per_sample));
  chunk_markers = std::min(chunk_markers, data.marker_count);
  std::vector<uint8_t> chunk(chunk_markers *
                             static_cast<size_t>(bytes_per_sample));

  const DecodeLut& lut = decode_lut();
  size_t chunk_begin = 0;
  while (chunk_begin < data.marker_count) {
    const size_t chunk_count =
        std::min(chunk_markers, data.marker_count - chunk_begin);
    const size_t expected_bytes = chunk_count * bytes_per_sample;
    if (std::fread(chunk.data(), 1, expected_bytes, bed.get()) !=
        expected_bytes) {
      fail("BED ended before the expected marker count: " + bed_path.string());
    }

#pragma omp parallel for schedule(static)
    for (size_t local = 0; local < chunk_count; ++local) {
      const size_t marker = chunk_begin + local;
      const uint8_t* source = chunk.data() + local * bytes_per_sample;
      const size_t base = marker * data.words;
      uint64_t called_count = 0;
      uint64_t alt_count = 0;
      for (size_t word = 0; word < data.words; ++word) {
        uint64_t high_word = 0;
        uint64_t low_word = 0;
        const size_t first_byte = word * 16U;
        const size_t byte_limit =
            std::min<size_t>(static_cast<size_t>(bytes_per_sample),
                             first_byte + 16U);
        for (size_t byte_index = first_byte; byte_index < byte_limit;
             ++byte_index) {
          const uint8_t byte = source[byte_index];
          const unsigned shift = 4U * static_cast<unsigned>(byte_index -
                                                            first_byte);
          high_word |= static_cast<uint64_t>(lut.high[byte]) << shift;
          low_word |= static_cast<uint64_t>(lut.low[byte]) << shift;
        }
        if (word + 1U == data.words) {
          high_word &= data.last_mask;
          low_word &= data.last_mask;
        }
        data.high[base + word] = high_word;
        data.low[base + word] = low_word;

        const uint64_t missing = high_word & low_word;
        uint64_t valid = ~missing;
        if (word + 1U == data.words) {
          valid &= data.last_mask;
        }
        called_count += static_cast<uint64_t>(__builtin_popcountll(valid));
        const uint64_t hom_alt = high_word & ~low_word;
        const uint64_t het = low_word & ~high_word;
        alt_count += 2ULL * static_cast<uint64_t>(
                                 __builtin_popcountll(hom_alt)) +
                     static_cast<uint64_t>(__builtin_popcountll(het));
      }
      data.called[marker] = called_count;
      data.alt_alleles[marker] = alt_count;
    }
    chunk_begin += chunk_count;
  }

  return data;
}

uint64_t minor_allele_count(const Dataset& data, uint32_t marker) {
  const uint64_t called = data.called[marker];
  const uint64_t alt = data.alt_alleles[marker];
  const uint64_t denominator = 2ULL * called;
  const uint64_t other = denominator - alt;
  return std::min(alt, other);
}

int compare_maf(const Dataset& data, uint32_t first, uint32_t second) {
  uint64_t first_num = minor_allele_count(data, first);
  uint64_t first_den = 2ULL * data.called[first];
  uint64_t second_num = minor_allele_count(data, second);
  uint64_t second_den = 2ULL * data.called[second];
  if (first_den == 0) {
    first_num = 0;
    first_den = 1;
  }
  if (second_den == 0) {
    second_num = 0;
    second_den = 1;
  }
  const __int128 left =
      static_cast<__int128>(first_num) * second_den;
  const __int128 right =
      static_cast<__int128>(second_num) * first_den;
  if (left > right) {
    return 1;
  }
  if (left < right) {
    return -1;
  }
  return 0;
}

bool representative_better(const Dataset& data, uint32_t candidate,
                           uint32_t current, uint32_t layer, uint64_t bin) {
  const uint64_t candidate_missing =
      static_cast<uint64_t>(data.sample_count) - data.called[candidate];
  const uint64_t current_missing =
      static_cast<uint64_t>(data.sample_count) - data.called[current];
  if (candidate_missing != current_missing) {
    return candidate_missing < current_missing;
  }

  const uint64_t center2 = 2ULL * bin * layer + layer + 1ULL;
  const uint64_t candidate_pos2 =
      2ULL * static_cast<uint64_t>(data.positions[candidate]);
  const uint64_t current_pos2 =
      2ULL * static_cast<uint64_t>(data.positions[current]);
  const uint64_t candidate_distance =
      candidate_pos2 >= center2 ? candidate_pos2 - center2
                                : center2 - candidate_pos2;
  const uint64_t current_distance =
      current_pos2 >= center2 ? current_pos2 - center2
                              : center2 - current_pos2;
  if (candidate_distance != current_distance) {
    return candidate_distance < current_distance;
  }

  const int maf_order = compare_maf(data, candidate, current);
  if (maf_order != 0) {
    return maf_order > 0;
  }
  return data.positions[candidate] < data.positions[current];
}

std::vector<uint32_t> select_representatives(
    const Dataset& data, const std::vector<uint32_t>& current,
    uint32_t layer) {
  std::vector<uint32_t> selected;
  selected.reserve(current.size());
  size_t index = 0;
  while (index < current.size()) {
    const uint64_t bin =
        (static_cast<uint64_t>(data.positions[current[index]]) - 1ULL) /
        layer;
    uint32_t best = current[index];
    size_t next = index + 1;
    while (next < current.size()) {
      const uint64_t next_bin =
          (static_cast<uint64_t>(data.positions[current[next]]) - 1ULL) /
          layer;
      if (next_bin != bin) {
        break;
      }
      if (representative_better(data, current[next], best, layer, bin)) {
        best = current[next];
      }
      ++next;
    }
    selected.push_back(best);
    index = next;
  }
  return selected;
}

struct PairStat {
  long double r2 = 0.0L;
  uint8_t code = 255;
};

inline PairStat compute_pair(const Dataset& data, uint32_t first_marker,
                             uint32_t second_marker) {
  const uint64_t* first_high =
      data.high.data() + static_cast<size_t>(first_marker) * data.words;
  const uint64_t* first_low =
      data.low.data() + static_cast<size_t>(first_marker) * data.words;
  const uint64_t* second_high =
      data.high.data() + static_cast<size_t>(second_marker) * data.words;
  const uint64_t* second_low =
      data.low.data() + static_cast<size_t>(second_marker) * data.words;

  uint64_t valid_count = 0;
  uint64_t first_high_count = 0;
  uint64_t first_low_count = 0;
  uint64_t second_high_count = 0;
  uint64_t second_low_count = 0;
  uint64_t high_high = 0;
  uint64_t high_low = 0;
  uint64_t low_high = 0;
  uint64_t low_low = 0;

  for (size_t word = 0; word < data.words; ++word) {
    const uint64_t high_first = first_high[word];
    const uint64_t low_first = first_low[word];
    const uint64_t high_second = second_high[word];
    const uint64_t low_second = second_low[word];

    uint64_t valid = ~((high_first & low_first) |
                       (high_second & low_second));
    if (word + 1U == data.words) {
      valid &= data.last_mask;
    }
    if (valid == 0) {
      continue;
    }

    valid_count += static_cast<uint64_t>(__builtin_popcountll(valid));
    const uint64_t first_high_valid = high_first & valid;
    const uint64_t first_low_valid = low_first & valid;
    const uint64_t second_high_valid = high_second & valid;
    const uint64_t second_low_valid = low_second & valid;

    first_high_count +=
        static_cast<uint64_t>(__builtin_popcountll(first_high_valid));
    first_low_count +=
        static_cast<uint64_t>(__builtin_popcountll(first_low_valid));
    second_high_count +=
        static_cast<uint64_t>(__builtin_popcountll(second_high_valid));
    second_low_count +=
        static_cast<uint64_t>(__builtin_popcountll(second_low_valid));
    high_high += static_cast<uint64_t>(__builtin_popcountll(
        first_high_valid & second_high_valid));
    high_low += static_cast<uint64_t>(__builtin_popcountll(
        first_high_valid & second_low_valid));
    low_high += static_cast<uint64_t>(__builtin_popcountll(
        first_low_valid & second_high_valid));
    low_low += static_cast<uint64_t>(__builtin_popcountll(
        first_low_valid & second_low_valid));
  }

  if (valid_count < 2U) {
    return PairStat{};
  }

  const __int128 n = static_cast<__int128>(valid_count);
  const __int128 sum_first =
      static_cast<__int128>(first_low_count) +
      2 * static_cast<__int128>(first_high_count);
  const __int128 sum_second =
      static_cast<__int128>(second_low_count) +
      2 * static_cast<__int128>(second_high_count);
  const __int128 sum_first_sq =
      static_cast<__int128>(first_low_count) +
      4 * static_cast<__int128>(first_high_count);
  const __int128 sum_second_sq =
      static_cast<__int128>(second_low_count) +
      4 * static_cast<__int128>(second_high_count);
  const __int128 sum_cross =
      static_cast<__int128>(low_low) +
      2 * static_cast<__int128>(high_low) +
      2 * static_cast<__int128>(low_high) +
      4 * static_cast<__int128>(high_high);

  const __int128 variance_first = n * sum_first_sq - sum_first * sum_first;
  const __int128 variance_second = n * sum_second_sq - sum_second * sum_second;
  if (variance_first <= 0 || variance_second <= 0) {
    return PairStat{};
  }

  const __int128 covariance = n * sum_cross - sum_first * sum_second;
  const long double covariance_ld = static_cast<long double>(covariance);
  long double r2 = (covariance_ld * covariance_ld) /
                   (static_cast<long double>(variance_first) *
                    static_cast<long double>(variance_second));
  if (!(r2 >= 0.0L)) {
    return PairStat{};
  }
  if (r2 > 1.0L) {
    r2 = 1.0L;
  }
  long double rounded = std::floor(r2 * 254.0L + 0.5L);
  if (rounded < 0.0L) {
    rounded = 0.0L;
  }
  if (rounded > 254.0L) {
    rounded = 254.0L;
  }
  return PairStat{r2, static_cast<uint8_t>(rounded)};
}

void write_layer_file(const Dataset& data, const fs::path& path,
                      const std::vector<uint32_t>& indices,
                      uint64_t max_distance) {
  const size_t marker_count = indices.size();
  if (marker_count > std::numeric_limits<uint32_t>::max()) {
    fail("LD layer marker count exceeds the uint32 header limit: " +
         path.string());
  }

  std::vector<uint32_t> ends(marker_count);
  size_t right = 0;
  for (size_t index = 0; index < marker_count; ++index) {
    if (right < index + 1U) {
      right = index + 1U;
    }
    const uint64_t position =
        static_cast<uint64_t>(data.positions[indices[index]]);
    while (right < marker_count) {
      const uint64_t later =
          static_cast<uint64_t>(data.positions[indices[right]]);
      if (later - position > max_distance) {
        break;
      }
      ++right;
    }
    ends[index] = static_cast<uint32_t>(right);
  }

  std::vector<uint64_t> offsets(marker_count + 1U, 0ULL);
  for (size_t index = 0; index < marker_count; ++index) {
    const uint64_t row_values =
        static_cast<uint64_t>(ends[index]) - (index + 1U);
    if (offsets[index] > std::numeric_limits<uint64_t>::max() - row_values) {
      fail("LD value offset overflow: " + path.string());
    }
    offsets[index + 1U] = offsets[index] + row_values;
  }

  FilePtr output = open_exclusive(path, "wb");
  write_u32_le(output.get(), static_cast<uint32_t>(marker_count), path);
  std::vector<uint32_t> file_positions(marker_count);
  for (size_t index = 0; index < marker_count; ++index) {
    file_positions[index] = data.positions[indices[index]];
  }
  write_positions_le(output.get(), file_positions, path);
  write_offsets_le(output.get(), offsets, path);

  std::vector<uint8_t> buffer(static_cast<size_t>(kTileValues));
  size_t row = 0;
  while (row < marker_count) {
    const uint64_t row_values = offsets[row + 1U] - offsets[row];
    if (row_values > kTileValues) {
      for (uint64_t segment = 0; segment < row_values;
           segment += kTileValues) {
        const uint64_t segment_values =
            std::min<uint64_t>(kTileValues, row_values - segment);
#pragma omp parallel for schedule(static)
        for (uint64_t offset_in_row = 0; offset_in_row < segment_values;
             ++offset_in_row) {
          const size_t later =
              row + 1U + static_cast<size_t>(segment + offset_in_row);
          buffer[static_cast<size_t>(offset_in_row)] =
              compute_pair(data, indices[row], indices[later]).code;
        }
        write_bytes(output.get(), buffer.data(),
                    static_cast<size_t>(segment_values), path);
      }
      ++row;
      continue;
    }

    size_t tile_end = row;
    uint64_t tile_values = 0;
    while (tile_end < marker_count) {
      const uint64_t candidate_values =
          offsets[tile_end + 1U] - offsets[tile_end];
      if (candidate_values > kTileValues ||
          tile_values + candidate_values > kTileValues) {
        break;
      }
      tile_values += candidate_values;
      ++tile_end;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (size_t current_row = row; current_row < tile_end; ++current_row) {
      const uint64_t base = offsets[current_row] - offsets[row];
      const size_t first_later = current_row + 1U;
      const size_t last_later = ends[current_row];
      for (size_t later = first_later; later < last_later; ++later) {
        buffer[static_cast<size_t>(base + (later - first_later))] =
            compute_pair(data, indices[current_row], indices[later]).code;
      }
    }
    write_bytes(output.get(), buffer.data(),
                static_cast<size_t>(tile_values), path);
    row = tile_end;
  }

  if (std::fflush(output.get()) != 0) {
    fail("flush failed for " + path.string() + ": " + errno_message());
  }
}

void write_density_file(const Dataset& data,
                        const std::vector<uint32_t>& representatives,
                        uint64_t length, const fs::path& path) {
  const uint64_t bin_count = (length + kMb - 1ULL) / kMb;
  const int threads = omp_get_max_threads();
  const size_t thread_count = static_cast<size_t>(threads);
  std::vector<long double> thread_sums(thread_count * bin_count, 0.0L);
  std::vector<uint64_t> thread_counts(thread_count * bin_count, 0ULL);

#pragma omp parallel
  {
    const size_t thread_id = static_cast<size_t>(omp_get_thread_num());
    long double* sums = thread_sums.data() + thread_id * bin_count;
    uint64_t* counts = thread_counts.data() + thread_id * bin_count;

#pragma omp for schedule(dynamic, 4)
    for (size_t first_index = 0; first_index < representatives.size();
         ++first_index) {
      const uint64_t first_position =
          static_cast<uint64_t>(data.positions[representatives[first_index]]);
      const uint64_t minimum_position = first_position + kDensityMin;
      const uint64_t maximum_position = first_position + kDensityMax;

      const auto lower = std::lower_bound(
          representatives.begin(), representatives.end(), minimum_position,
          [&data](uint32_t marker, uint64_t position) {
            return static_cast<uint64_t>(data.positions[marker]) < position;
          });
      const auto upper = std::upper_bound(
          representatives.begin(), representatives.end(), maximum_position,
          [&data](uint64_t position, uint32_t marker) {
            return position < static_cast<uint64_t>(data.positions[marker]);
          });
      size_t first_later =
          static_cast<size_t>(lower - representatives.begin());
      const size_t last_later =
          static_cast<size_t>(upper - representatives.begin());
      if (first_later < first_index + 1U) {
        first_later = first_index + 1U;
      }

      for (size_t second_index = first_later; second_index < last_later;
           ++second_index) {
        const PairStat pair =
            compute_pair(data, representatives[first_index],
                         representatives[second_index]);
        if (pair.code == 255) {
          continue;
        }
        const uint64_t sum_positions =
            first_position +
            static_cast<uint64_t>(
                data.positions[representatives[second_index]]);
        const uint64_t bin = (sum_positions - 1ULL) / (2ULL * kMb);
        if (bin < bin_count) {
          sums[bin] += pair.r2;
          counts[bin] += 1ULL;
        }
      }
    }
  }

  std::vector<long double> total_sums(bin_count, 0.0L);
  std::vector<uint64_t> total_counts(bin_count, 0ULL);
  for (size_t thread_id = 0; thread_id < thread_count; ++thread_id) {
    for (uint64_t bin = 0; bin < bin_count; ++bin) {
      const size_t offset = thread_id * bin_count + static_cast<size_t>(bin);
      total_sums[bin] += thread_sums[offset];
      total_counts[bin] += thread_counts[offset];
    }
  }

  FilePtr output = open_exclusive(path, "wb");
  if (std::fputs("start\tend\tn\tmean_r2\n", output.get()) < 0) {
    fail("write failed for " + path.string() + ": " + errno_message());
  }
  for (uint64_t bin = 0; bin < bin_count; ++bin) {
    const uint64_t start = bin * kMb + 1ULL;
    const uint64_t end = std::min<uint64_t>(start + kMb - 1ULL, length);
    const uint64_t count = total_counts[bin];
    if (std::fprintf(output.get(), "%llu\t%llu\t%llu\t",
                     static_cast<unsigned long long>(start),
                     static_cast<unsigned long long>(end),
                     static_cast<unsigned long long>(count)) < 0) {
      fail("write failed for " + path.string() + ": " + errno_message());
    }
    if (count == 0) {
      if (std::fputs("NA\n", output.get()) < 0) {
        fail("write failed for " + path.string() + ": " + errno_message());
      }
    } else {
      const long double mean =
          total_sums[bin] / static_cast<long double>(count);
      if (std::fprintf(output.get(), "%.12Lg\n", mean) < 0) {
        fail("write failed for " + path.string() + ": " + errno_message());
      }
    }
  }
  if (std::fflush(output.get()) != 0) {
    fail("flush failed for " + path.string() + ": " + errno_message());
  }
}

std::vector<fs::path> output_paths(const fs::path& directory,
                                   const std::string& chrom) {
  std::vector<fs::path> paths;
  paths.reserve(kLayers.size() + 1U);
  for (const LayerSpec& layer : kLayers) {
    paths.push_back(directory /
                    (chrom + "." + std::string(layer.suffix) + ".ld"));
  }
  paths.push_back(directory / (chrom + ".density.tsv"));
  return paths;
}

void print_usage(std::FILE* stream) {
  std::fputs(
      "usage: atlas_r2 PREFIX CHROM LENGTH_BP OUTPUT_DIR THREADS "
      "[START_BP END_BP]\n",
      stream);
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc != 6 && argc != 8) {
      print_usage(stderr);
      return 2;
    }

    const fs::path prefix(argv[1]);
    const std::string chrom(argv[2]);
    if (chrom.empty() || chrom.find('/') != std::string::npos ||
        chrom.find('\\') != std::string::npos) {
      fail("CHROM must be a plain chromosome name");
    }
    const uint64_t length =
        parse_cli_uint(argv[3], "LENGTH_BP", 1ULL,
                       std::numeric_limits<uint32_t>::max());
    const fs::path output_dir(argv[4]);
    const uint64_t threads_value =
        parse_cli_uint(argv[5], "THREADS", 1ULL,
                       static_cast<uint64_t>(std::numeric_limits<int>::max()));
    const int threads = static_cast<int>(threads_value);

    bool has_bounds = false;
    uint64_t start_bp = 0;
    uint64_t end_bp = 0;
    if (argc == 8) {
      has_bounds = true;
      start_bp = parse_cli_uint(argv[6], "START_BP", 1ULL, length);
      end_bp = parse_cli_uint(argv[7], "END_BP", 1ULL, length);
      if (start_bp > end_bp) {
        fail("START_BP must not exceed END_BP");
      }
    }

    std::error_code status_error;
    if (!fs::is_directory(output_dir, status_error)) {
      fail("OUTPUT_DIR must be an existing directory: " +
           output_dir.string());
    }
    const std::vector<fs::path> targets = output_paths(output_dir, chrom);
    for (const fs::path& target : targets) {
      if (fs::exists(target, status_error)) {
        fail("refusing to overwrite existing output: " + target.string());
      }
      if (status_error) {
        fail("cannot inspect output path: " + target.string());
      }
    }

    omp_set_dynamic(0);
    omp_set_num_threads(threads);

    Dataset data = read_dataset(prefix, chrom, length);

    std::vector<uint32_t> current;
    if (has_bounds) {
      current.reserve(data.marker_count);
      for (size_t marker = 0; marker < data.marker_count; ++marker) {
        const uint64_t position = data.positions[marker];
        if (position >= start_bp && position <= end_bp) {
          current.push_back(static_cast<uint32_t>(marker));
        }
      }
    } else {
      current.resize(data.marker_count);
      for (size_t marker = 0; marker < data.marker_count; ++marker) {
        current[marker] = static_cast<uint32_t>(marker);
      }
    }

    std::vector<uint32_t> representatives_1000;
    for (const LayerSpec& layer : kLayers) {
      std::vector<uint32_t> selected;
      const std::vector<uint32_t>* indices = &current;
      if (layer.step != 0) {
        selected = select_representatives(data, current, layer.step);
        indices = &selected;
      }
      const fs::path target =
          output_dir /
          (chrom + "." + std::string(layer.suffix) + ".ld");
      write_layer_file(data, target, *indices, layer.max_distance);
      if (layer.step == 1000) {
        representatives_1000 = *indices;
      }
      if (layer.step != 0) {
        current = std::move(selected);
      }
    }

    write_density_file(data, representatives_1000, length,
                       output_dir / (chrom + ".density.tsv"));
    return 0;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "atlas_r2: error: %s\n", error.what());
    return 1;
  } catch (...) {
    std::fputs("atlas_r2: error: unknown failure\n", stderr);
    return 1;
  }
}

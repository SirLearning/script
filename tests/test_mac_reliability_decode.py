"""Check sampled BED orientation, ties, missingness, and bin boundaries."""

from scripts.mac_reliability_decode import decode, mac_bin


def test_bins():
    assert [mac_bin(x) for x in (0, 1, 2, 3, 4, 5, 9, 10, 19, 20, 49, 50)] == [
        '0', '1', '2', '3', '4', '5-9', '5-9', '10-19', '10-19', '20-49', '20-49', '50+']


def test_minor_orientation_carriers_and_ties(tmp_path):
    prefix = tmp_path / 'chr001'
    prefix.with_suffix('.fam').write_text(''.join(f'0 s{i} 0 0 0 -9\n' for i in range(5)))
    prefix.with_suffix('.bim').write_text(''.join(f'1 v{i} 0 {i + 1} A G\n' for i in range(7)))
    calls = [[2, 3, 3, 1, 3], [0, 2, 0, 1, 0], [0, 3, 0, 1, 0], [0, 3, 1, 1, 1],
             [1, 1, 1, 1, 1], [0, 0, 0, 0, 0], [2, 2, 3, 3, 3]]
    payload = bytearray(b'\x6c\x1b\x01')
    for row in calls:
        padded = row + [0] * 3
        payload.extend(sum(padded[i + j] << (2 * j) for j in range(4)) for i in (0, 4))
    prefix.with_suffix('.bed').write_bytes(payload)
    rows = list(decode(prefix, 'A', 'discovery', 0.1, 42))
    assert [(r[10], r[12], r[13], r[14], r[20]) for r in rows[:4]] == [
        (1, 1, 0, 1, '0/1'), (1, 1, 0, 1, '0/1'),
        (2, 0, 1, 1, '0/0'), (2, 0, '', '', '')]
    assert rows[3][17] == 1
    assert rows[4][10:12] == ['', 'all_missing']
    assert rows[5][10:12] == [0, '0']
    assert rows[0][21] == 1.0
    assert rows[6][19] != rows[6][22]
    assert rows[6][21] == 0.5 and rows[6][24] == 1.0

nextflow.enable.dsl=2

// Frozen site-MQ reference under test_plink/process/v1_pileup_mq.
// Files sit at the directory root. Older trees still use reference/.

def siteMqStoreDir(mq_dir) {
    def root = new File("${mq_dir}")
    def names = root.isDirectory() ? root.list() : null
    if (names != null && names.any { String name -> name.contains('.site_mq.ref.') }) {
        return "${mq_dir}"
    }
    def nested = new File("${mq_dir}/reference")
    if (nested.isDirectory()) {
        return "${mq_dir}/reference"
    }
    return "${mq_dir}"
}

def hasSiteMqRef(mq_dir, id) {
    def store = siteMqStoreDir(mq_dir)
    file("${store}/${id}.site_mq.ref.txt.gz").exists() ||
        file("${store}/${id}.site_mq.ref.txt").exists()
}

def siteMqRefPath(mq_dir, id) {
    def store = siteMqStoreDir(mq_dir)
    def gz = file("${store}/${id}.site_mq.ref.txt.gz")
    if (gz.exists()) {
        return gz
    }
    return file("${store}/${id}.site_mq.ref.txt")
}

def siteMqCallsPath(mq_dir, id) {
    return file("${siteMqStoreDir(mq_dir)}/${id}.site_mq.calls.tsv.gz")
}

def countSiteMqRefs(mq_dir) {
    def ref_dir = new File(siteMqStoreDir(mq_dir))
    if (!ref_dir.isDirectory()) {
        return 0
    }
    ref_dir.list({ _dir, name -> name.endsWith('.site_mq.ref.txt.gz') } as FilenameFilter)?.length ?: 0
}

// True when process_dir/variant already has per-subgenome MQ annotation (*.mq.info.tsv).
def hasVariantMqForMergedTests(process_dir) {
    if (!process_dir) {
        return false
    }
    def subgenomes = ['A', 'B', 'D', 'Others']
    return subgenomes.every { sg ->
        file("${process_dir}/variant/${sg}.mq.info.tsv").exists()
    }
}

def siteMqRefTabixBgzPath(mq_dir, id) {
    return file("${siteMqStoreDir(mq_dir)}/${id}.site_mq.ref.txt.bgz")
}

def hasSiteMqRefTabix(mq_dir, id) {
    def store = siteMqStoreDir(mq_dir)
    return file("${store}/${id}.site_mq.ref.txt.bgz").exists() &&
        file("${store}/${id}.site_mq.ref.txt.bgz.tbi").exists()
}

nextflow.enable.dsl=2

// Frozen per-chromosome TIGER popdepth grids.
// v1_popdep stores them under site/; older trees use variant/.

def popdepGridRoot() {
    return params.popdep_density_dir ?: params.popdep_publish_dir ?: params.popdep_dir
}

def popdepGridDir(popdep_dir) {
    def site = new File("${popdep_dir}/site")
    if (site.isDirectory()) {
        def names = site.list()
        if (names != null && names.any { String name -> name.contains('.popdep.txt') }) {
            return "${popdep_dir}/site"
        }
    }
    return "${popdep_dir}/variant"
}

def popdepChrPath(popdep_dir, id) {
    return file("${popdepGridDir(popdep_dir)}/${id}.popdep.txt")
}

def popdepChrBgzPath(popdep_dir, id) {
    return file("${popdepGridDir(popdep_dir)}/${id}.popdep.txt.bgz")
}

def hasPopdepForChr(popdep_dir, id) {
    return popdepChrBgzPath(popdep_dir, id).exists() ||
        popdepChrPath(popdep_dir, id).exists()
}

def countPopdeps(popdep_dir) {
    def variant_dir = new File(popdepGridDir(popdep_dir))
    if (!variant_dir.isDirectory()) {
        return 0
    }
    def bgz = variant_dir.list({ _dir, name -> name.endsWith('.popdep.txt.bgz') } as FilenameFilter)?.length ?: 0
    if (bgz > 0) {
        return bgz
    }
    return variant_dir.list({ _dir, name -> name.endsWith('.popdep.txt') && !name.endsWith('.popdep.txt.bgz') } as FilenameFilter)?.length ?: 0
}

// True when process_dir/variant already has per-subgenome popdepth annotation (*.popdep.info.tsv).
def hasVariantPopdepForMergedTests(process_dir) {
    if (!process_dir) {
        return false
    }
    def subgenomes = ['A', 'B', 'D', 'Others']
    return subgenomes.every { sg ->
        file("${process_dir}/variant/${sg}.popdep.info.tsv").exists()
    }
}

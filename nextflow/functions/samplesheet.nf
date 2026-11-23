// Samplesheet access. params.samplesheet is a CSV with columns:
//   sample   - sample name used in outputs (e.g. Daughter)
//   role     - child | father | mother
//   type     - hifi | ont | illumina_r1 | illumina_r2 | bgi_r1 | bgi_r2 | bgi_bam | md5 (provider checksum list)
//              | hifi_modbam | ont_modbam (optional: unaligned reads BAM with MM/ML base-modification tags,
//              the input of CpG methylation; FASTQ loses these tags)
//   path     - file or glob (globs: e.g. every lane of an Illumina run); relative paths are taken
//              relative to the samplesheet's own folder
//   coverage - read coverage, required for ont rows (Flye --asm-coverage decision)

def samplesheetRows() {
    if (!params.samplesheet) {
        error "Missing --samplesheet (see samplesheets/ and functions/samplesheet.nf)"
    }
    def rows = file(params.samplesheet, checkIfExists: true).splitCsv(header: true)
    def roles = ['child', 'father', 'mother']
    def types = ['hifi', 'ont', 'illumina_r1', 'illumina_r2', 'bgi_r1', 'bgi_r2', 'bgi_bam', 'md5', 'hifi_modbam', 'ont_modbam']
    rows.each { r ->
        if (!(r.role in roles)) {
            error "samplesheet: role '${r.role}' of ${r.sample} is not one of ${roles}"
        }
        if (!(r.type in types)) {
            error "samplesheet: type '${r.type}' of ${r.sample} is not one of ${types}"
        }
        if (r.type == 'ont' && !r.coverage) {
            error "samplesheet: ont row of ${r.sample} needs a coverage value"
        }
    }
    return rows
}

// Absolute path (or glob) of a samplesheet row
def rowPath(row) {
    return row.path.startsWith('/') ? row.path : "${file(params.samplesheet).parent}/${row.path}"
}

// Sample name of a role (exactly one sample per role)
def sampleName(String role) {
    def names = samplesheetRows().findAll { r -> r.role == role }.collect { r -> r.sample }.unique()
    if (names.size() != 1) {
        error "samplesheet: expected one sample with role '${role}', found ${names}"
    }
    return names[0]
}

// All files of one read type for a role, sorted (so R1/R2 lane lists pair up); fails if none exist
def readFiles(String role, String type) {
    def rows = samplesheetRows().findAll { r -> r.role == role && r.type == type }
    if (!rows) {
        error "samplesheet: no '${type}' reads for role '${role}'"
    }
    return rows.collectMany { r -> files(rowPath(r), checkIfExists: true) }.sort()
}

// Files of an optional read type for a role: empty list when the samplesheet has none
def optionalReadFiles(String role, String type) {
    def rows = samplesheetRows().findAll { r -> r.role == role && r.type == type }
    return rows.collectMany { r -> files(rowPath(r), checkIfExists: true) }.sort()
}

// Exactly one file of a read type for a role
def readFile(String role, String type) {
    def fs = readFiles(role, type)
    if (fs.size() != 1) {
        error "samplesheet: expected one '${type}' file for role '${role}', found ${fs.size()}"
    }
    return fs[0]
}

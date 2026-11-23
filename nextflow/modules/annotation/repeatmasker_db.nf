// RepeatMasker library with the Dfam partition that holds human (partition 7). Bioconda's RepeatMasker
// ships only the root partition. Built once into params.db_dir (storeDir): a copy of the package's
// Libraries dir + the partition, with rmlib.config listing both (what RepeatMasker's configure records).
process REPEATMASKER_DB {
    label 'process_low'
    conda "${projectDir}/envs/repeatmasker.lock.txt"
    storeDir "${params.db_dir}/repeatmasker_${params.dfam_partition_url.tokenize('/')[-1].replace('.h5.gz', '')}"

    input:
    path partition_gz
    val md5

    output:
    path "Libraries", emit: libdir

    script:
    """
    set -o pipefail
    python3 -c "import hashlib, sys; h = hashlib.md5(); f = open('${partition_gz}', 'rb'); [h.update(b) for b in iter(lambda: f.read(1 << 24), b'')]; sys.exit(0 if h.hexdigest() == '${md5}' else 'md5 mismatch: ${partition_gz}')"
    RM=\$(dirname \$(readlink -f \$(command -v RepeatMasker)))
    cp -rL \$RM/Libraries Libraries
    gzip -dc ${partition_gz} > Libraries/famdb/${partition_gz.name.replace('.gz', '')}
    python3 - <<'PY'
import os
d = "Libraries/famdb"
files = sorted(f for f in os.listdir(d) if f.endswith(".h5"))
body = ",\\n".join(f"    '{f}' => {{ 'size' => {os.path.getsize(os.path.join(d, f))} }}" for f in files)
lst = ", ".join(f"'{f}'" for f in files)
open(os.path.join(d, "rmlib.config"), "w").write("{\\n  'famdb_files' => {\\n" + body + "\\n  },\\n  'files' => [ " + lst + " ]\\n}\\n")
PY
    python3 \$RM/famdb.py -i Libraries/famdb info | head -20
    """

    stub:
    """
    mkdir -p Libraries/famdb
    """
}

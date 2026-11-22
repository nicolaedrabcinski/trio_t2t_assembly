include { FETCH_REFERENCE } from '../modules/utils/fetch_reference'
include { REF_MD5_CHECK   } from '../modules/qc/ref_md5_check'

// Pinned references: source URL + md5 of the decompressed file (params.references)
def referenceList() {
    return [
        [name: 'chm13v2.0.fa',               param: 'chm13_ref',   url: params.chm13_url,   md5: params.chm13_md5],
        [name: 'GRCh38.fa',                  param: 'grch38_ref',  url: params.grch38_url,  md5: params.grch38_md5],
        [name: 'gencode.v48.annotation.gtf', param: 'gencode_gtf', url: params.gencode_url, md5: params.gencode_md5],
    ]
}

// --mode refs: download every reference from its pinned URL into --outdir and verify it
workflow FETCH_REFERENCES {
    main:
    FETCH_REFERENCE(channel.fromList(referenceList()).map { r -> [r.name, file(r.url), r.md5] })

    emit:
    files = FETCH_REFERENCE.out.file
}

// Every run: the configured reference files must match the pinned md5 (runs beside the analysis)
workflow CHECK_REFERENCES {
    main:
    REF_MD5_CHECK(
        channel.fromList(referenceList().findAll { r -> params[r.param] && r.md5 })
            .map { r -> [r.name, file(params[r.param], checkIfExists: true), r.md5] }
    )

    emit:
    result = REF_MD5_CHECK.out.result
}

include { MD5_CHECK } from '../modules/qc/md5_check'
include { samplesheetRows; rowPath } from '../functions/samplesheet'

// Checksums of the delivered reads (samplesheet rows of type 'md5'), for every sample that has them.
// Runs beside the analysis; a mismatch stops the run (MD5_CHECK errorStrategy 'terminate').
workflow CHECK_INPUTS {
    main:
    def rows = samplesheetRows()
    def samples_with_md5 = rows.findAll { r -> r.type == 'md5' }.collect { r -> r.sample }.unique()
    ch_md5 = channel.fromList(samples_with_md5).map { s ->
        def data = rows.findAll { r -> r.sample == s && r.type != 'md5' }
                       .collectMany { r -> files(rowPath(r), checkIfExists: true) }
        def lists = rows.findAll { r -> r.sample == s && r.type == 'md5' }
                        .collectMany { r -> files(rowPath(r), checkIfExists: true) }
        [s, data, lists]
    }
    MD5_CHECK(ch_md5)

    emit:
    reports = MD5_CHECK.out.report
}

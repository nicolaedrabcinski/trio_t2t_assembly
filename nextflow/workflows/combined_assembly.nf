include { sampleName; readFiles; readFile; optionalReadFiles } from '../functions/samplesheet'
include { MERYL_COUNT                              } from '../modules/kmer/meryl_count'
include { MERYL_COUNT_HPC                          } from '../modules/kmer/meryl_count_hpc'
include { MERYL_DIFFERENCE as MERYL_DIFF_PAT       } from '../modules/kmer/meryl_ops'
include { MERYL_DIFFERENCE as MERYL_DIFF_MAT       } from '../modules/kmer/meryl_ops'
include { MERYL_DIFFERENCE as MERYL_DIFF_PAT_HPC   } from '../modules/kmer/meryl_ops'
include { MERYL_DIFFERENCE as MERYL_DIFF_MAT_HPC   } from '../modules/kmer/meryl_ops'
include { MERYL_UNION                              } from '../modules/kmer/meryl_ops'
include { YAK_COUNT as YAK_COUNT_TRIO              } from '../modules/kmer/yak_count'
include { HIFIASM_TRIO                             } from '../modules/assembly/hifiasm'
include { VERKKO                                   } from '../modules/assembly/verkko'
include { GFA_TO_FASTA                             } from '../modules/utils/gfa_to_fasta'
include { TGS_GAPCLOSER                            } from '../modules/utils/tgs_gapcloser'
include { MINIMAP2_ASM_TO_REF                      } from '../modules/utils/minimap2_asm_to_ref'
include { SCAFFOLD_BY_TEMPLATE                     } from '../modules/utils/scaffold_by_template'
include { SAMTOOLS_FAIDX                           } from '../modules/utils/samtools_faidx'
include { SEQKIT_STATS as SEQKIT_STATS_RAW         } from '../modules/qc/seqkit_stats'
include { SEQKIT_STATS as SEQKIT_STATS_FINAL       } from '../modules/qc/seqkit_stats'
include { INSPECTOR                                } from '../modules/eval/inspector'
include { MERQURY                                  } from '../modules/polishing/merqury'
include { WINNOWMAP2 as WINNOWMAP2_HIFI            } from '../modules/polishing/winnowmap2'
include { ALIGN_MODBAM as ALIGN_MODBAM_HIFI        } from '../modules/methylation/align_modbam'
include { ALIGN_MODBAM as ALIGN_MODBAM_ONT         } from '../modules/methylation/align_modbam'
include { WINNOWMAP2 as WINNOWMAP2_POLISH          } from '../modules/polishing/winnowmap2'
include { NEXTPOLISH2                              } from '../modules/polishing/nextpolish2'
include { PBCPG                                    } from '../modules/methylation/pbcpg'
include { MODKIT                                   } from '../modules/methylation/modkit'
include { SYRI                                     } from '../modules/sv/syri'
include { SVIM_ASM                                 } from '../modules/sv/svim_asm'
include { MASK_REF                                 } from '../modules/sv/mask_ref'
include { JASMINE_MERGE as JASMINE_MERGE_HAP        } from '../modules/sv/jasmine'
include { JASMINE_MERGE                            } from '../modules/sv/jasmine'
include { REPEATMASKER                             } from '../modules/annotation/repeatmasker'
include { REPEATMASKER_DB                          } from '../modules/annotation/repeatmasker_db'
include { LIFTOFF                                  } from '../modules/annotation/liftoff'
include { MERYL_HISTOGRAM                          } from '../modules/kmer/meryl_histogram'
include { YAK_TRIOBIN                              } from '../modules/kmer/yak_triobin'
include { TELOMERE_PATCH                           } from '../modules/utils/telomere_patch'
include { ADD_CHRM                                 } from '../modules/utils/add_chrm'
include { WINNOWMAP2 as WINNOWMAP2_DV              } from '../modules/polishing/winnowmap2'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_DV      } from '../modules/utils/samtools_faidx'
include { DEEPVARIANT                              } from '../modules/polishing/deepvariant'
include { VCF_HOMALT                               } from '../modules/polishing/vcf_homalt'
include { MERFIN_POLISH                            } from '../modules/polishing/merfin'
include { BCFTOOLS_POLISH                          } from '../modules/polishing/bcftools_polish'
include { BWA_MEM                                  } from '../modules/polishing/bwa_mem'
include { CRAQ                                     } from '../modules/eval/craq'
include { ALIGN_DIPLOID                            } from '../modules/eval/align_diploid'
include { FLAGGER                                  } from '../modules/eval/flagger'
include { HUMAS_HMMER                              } from '../modules/annotation/humas_hmmer'
include { LIFTOVER                                 } from '../modules/annotation/liftover'
include { T2T_STATUS                               } from '../modules/eval/t2t_status'
include { YAK_TRIOEVAL                             } from '../modules/eval/yak_trioeval'
include { COMPLEASM_DB; COMPLEASM                  } from '../modules/eval/compleasm'
include { SUMMARY_REPORT                           } from '../modules/eval/summary_report'

workflow COMBINED_ASSEMBLY {
    // Full T2T haplotype-resolved assembly: HiFi + ONT ultra-long + trio k-mers
    // Replicates Sarashetti et al. 2025 (bioRxiv 2025.07.12.664550)
    //
    // Polishing: NextPolish2 (HiFi k-mer correction) replaces paper's DeepVariant.
    // DeepVariant (bioconda) requires tensorflow-gpu — incompatible without CUDA.

    main:

    // Samples by role (samplesheet); Illumina = R1 and R2 files of every lane, sorted so lanes pair up
    def child  = sampleName('child')
    def father = sampleName('father')
    def mother = sampleName('mother')
    def child_hifi = readFile('child', 'hifi')
    def child_ont  = readFile('child', 'ont')
    // CpG methylation needs reads that kept their MM/ML tags (optional samplesheet rows)
    def child_hifi_modbam = optionalReadFiles('child', 'hifi_modbam')
    def child_ont_modbam  = optionalReadFiles('child', 'ont_modbam')
    def illumina = { role -> [sampleName(role), readFiles(role, 'illumina_r1'), readFiles(role, 'illumina_r2')] }

    // ── Step 1: k-mer databases from Illumina reads (k=21) ──────────────────
    // Non-HPC: for Hifiasm (-1/-2 requires non-HPC space, hifiasm 0.16+ does NOT apply HPC internally)
    ch_kmer_samples = Channel.of('father', 'mother', 'child').map(illumina)
    MERYL_COUNT(ch_kmer_samples, 21)

    ch_father_db   = MERYL_COUNT.out.meryl_db.filter { r -> r[0] == father }
    ch_mother_db   = MERYL_COUNT.out.meryl_db.filter { r -> r[0] == mother }
    ch_daughter_db = MERYL_COUNT.out.meryl_db.filter { r -> r[0] == child }

    // HPC-compressed: for Verkko (--hap-kmers requires k-mers in homopolymer-compressed space)
    ch_kmer_parents = Channel.of('father', 'mother').map(illumina)
    MERYL_COUNT_HPC(ch_kmer_parents, 21)

    ch_father_hpc = MERYL_COUNT_HPC.out.meryl_db.filter { r -> r[0] == father }
    ch_mother_hpc = MERYL_COUNT_HPC.out.meryl_db.filter { r -> r[0] == mother }

    // ── Step 2: Haplotype-specific k-mers ───────────────────────────────────
    // Non-HPC diffs → Hifiasm
    MERYL_DIFF_PAT(ch_father_db, ch_mother_db, 'pat_specific_k21')
    MERYL_DIFF_MAT(ch_mother_db, ch_father_db, 'mat_specific_k21')

    ch_pat_kmers = MERYL_DIFF_PAT.out.meryl_db
    ch_mat_kmers = MERYL_DIFF_MAT.out.meryl_db

    // HPC diffs → Verkko
    MERYL_DIFF_PAT_HPC(ch_father_hpc, ch_mother_hpc, 'pat_specific_k21_hpc')
    MERYL_DIFF_MAT_HPC(ch_mother_hpc, ch_father_hpc, 'mat_specific_k21_hpc')

    ch_pat_kmers_hpc = MERYL_DIFF_PAT_HPC.out.meryl_db
    ch_mat_kmers_hpc = MERYL_DIFF_MAT_HPC.out.meryl_db

    // Yak k-mer dumps → Hifiasm trio-binning (-1/-2 require "yak count" output,
    // NOT meryl databases — hifiasm silently mis-parses meryl dirs and never
    // emits hap1/hap2 contigs; see 2026-05-31 postmortem)
    ch_yak_reads = Channel.of('father', 'mother', 'child').map(illumina)
    YAK_COUNT_TRIO(ch_yak_reads)

    ch_father_yak = YAK_COUNT_TRIO.out.yak_db.filter { r -> r[0] == father }.map { r -> r[1] }
    ch_mother_yak = YAK_COUNT_TRIO.out.yak_db.filter { r -> r[0] == mother }.map { r -> r[1] }
    ch_daughter_yak = YAK_COUNT_TRIO.out.yak_db
        .filter { r -> r[0] == child }
        .map { sample_id, yak -> [sample_id, yak] }

    // ── Step 3a: Hifiasm trio ────────────────────────────────────────────────
    ch_hifiasm_input = ch_father_yak
        .combine(ch_mother_yak)
        .map { pat, mat ->
            [child,
             child_hifi,
             params.hifiasm_ul ? child_ont : [],   // --ul only for ultra-long ONT (see params.hifiasm_ul)
             pat, mat]
        }
    HIFIASM_TRIO(ch_hifiasm_input, params.hifiasm_hom_cov)
    ch_hap1_gfa = HIFIASM_TRIO.out.hap1_gfa
    ch_hap2_gfa = HIFIASM_TRIO.out.hap2_gfa

    // Convert haplotype GFAs to FASTA
    GFA_TO_FASTA(
        ch_hap1_gfa.map { s, gfa -> [s, 'hap1_paternal', gfa] }
        .mix(ch_hap2_gfa.map { s, gfa -> [s, 'hap2_maternal', gfa] })
    )

    // Quick stats on raw Hifiasm contigs
    SEQKIT_STATS_RAW(
        GFA_TO_FASTA.out.fasta.map { s, hap, fa -> [s, "hifiasm_trio_${hap}", fa] }
    )

    // ── Step 3c: Polish Hifiasm contigs with HiFi reads (NextPolish2) ────────
    // Align HiFi reads to raw contigs, then correct remaining errors
    WINNOWMAP2_POLISH(
        GFA_TO_FASTA.out.fasta.map { s, hap, fa ->
            [s, hap, fa, child_hifi]
        },
        'hifi'
    )
    // NextPolish2 takes the HiFi BAM, assembly, and short-read yak k-mer database.
    NEXTPOLISH2(
        GFA_TO_FASTA.out.fasta
            .join(
                WINNOWMAP2_POLISH.out.bam_bai.map { s, hap, rt, bam, bai -> [s, hap, bam, bai] },
                by: [0, 1]
            )
            .combine(ch_daughter_yak, by: 0)   // one yak dump for both haplotypes (join would pair it with only one)
            .map { s, hap, fa, bam, bai, yak -> [s, hap, fa, bam, bai, yak] }
    )

    // ── Step 3b: Verkko trio ─────────────────────────────────────────────────
    // Uses HPC k-mers: Verkko assembles in HPC space, --hap-kmers must match
    ch_verkko_input = ch_pat_kmers_hpc
        .combine(ch_mat_kmers_hpc)
        .map { pat, mat ->
            [child, 'combined',
             child_hifi,
             child_ont,
             pat, mat]
        }
    VERKKO(ch_verkko_input)

    // ── Step 4: Contig selection + template-based scaffolding (CHM13) ────────
    // Per haplotype, candidates from both assemblers (Verkko, polished Hifiasm) are aligned to
    // CHM13; the best chromosome-scale contigs are selected (contiguity + telomeres) and
    // scaffolded with N gaps. Verkko: haplotype1 = paternal (1st --hap-kmers set), haplotype2 = maternal.
    ch_verkko_haps = VERKKO.out.fasta.flatMap { s, _mode, fas ->
        [1, 2].collect { n ->
            def fa = fas.find { f -> f.name == "assembly.haplotype${n}.fasta" }
            if (!fa) {
                error("Verkko trio run has no assembly.haplotype${n}.fasta")
            }
            [s, n == 1 ? 'hap1_paternal' : 'hap2_maternal', 'verkko', fa]
        }
    }

    MINIMAP2_ASM_TO_REF(
        ch_verkko_haps
            .mix(NEXTPOLISH2.out.assembly.map { s, hap, fa -> [s, hap, 'hifiasm', fa] })
            .map { s, hap, asm, fa -> [s, hap, asm, fa, file(params.chm13_ref)] }
    )
    ch_asm_vs_ref = MINIMAP2_ASM_TO_REF.out.paf
        .map { s, hap, asm, fa, paf -> [[s, hap], asm, fa, paf] }
        .groupTuple()
        .map { k, asms, fas, pafs -> [k[0], k[1], asms, fas, pafs] }
    SCAFFOLD_BY_TEMPLATE(ch_asm_vs_ref)

    // ── Step 5: Gap filling with ONT reads (only scaffolds that contain N) ───
    TGS_GAPCLOSER(
        SCAFFOLD_BY_TEMPLATE.out.assembly.map { s, hap, fa ->
            [s, hap, fa, child_ont]
        }
    )

    // ── Step 6: Haplotype-binned reads (yak triobin with the parental yak dumps) ──
    ch_parent_yaks = ch_father_yak.combine(ch_mother_yak)
    YAK_TRIOBIN(
        channel.of([child, 'hifi', child_hifi], [child, 'ont', child_ont])
            .combine(ch_parent_yaks)
    )
    // [s, hap, read_type, reads]
    ch_binned = YAK_TRIOBIN.out.reads.flatMap { s, rt, pat, mat ->
        [[s, 'hap1_paternal', rt, pat], [s, 'hap2_maternal', rt, mat]]
    }
    ch_binned_hifi = ch_binned.filter { _s, _h, rt, _r -> rt == 'hifi' }.map { s, h, _rt, r -> [s, h, r] }
    ch_binned_ont  = ch_binned.filter { _s, _h, rt, _r -> rt == 'ont'  }.map { s, h, _rt, r -> [s, h, r] }

    // ── Step 6b: mitochondrial genome from the contigs, in the maternal haplotype only ──
    ch_gapclosed = TGS_GAPCLOSER.out.assembly.branch { _s, hap, _fa ->
        mt: hap == params.chrm_hap
        other: true
    }
    ADD_CHRM(ch_gapclosed.mt.join(ch_asm_vs_ref, by: [0, 1]))

    // ── Step 7: Telomere patching (reads of the same haplotype) ──────────────
    TELOMERE_PATCH(
        ch_gapclosed.other.mix(ADD_CHRM.out.assembly)
            .join(ch_binned_hifi, by: [0, 1])
            .join(ch_binned_ont, by: [0, 1])
    )

    // ── Step 8: Polishing (T2T-polish): binned HiFi -> DeepVariant -> hom-ALT PASS -> merfin -> consensus ──
    WINNOWMAP2_DV(TELOMERE_PATCH.out.assembly.join(ch_binned_hifi, by: [0, 1]), 'hifi')
    SAMTOOLS_FAIDX_DV(TELOMERE_PATCH.out.assembly)
    DEEPVARIANT(
        SAMTOOLS_FAIDX_DV.out.fasta_fai
            .join(WINNOWMAP2_DV.out.bam_bai.map { s, h, _rt, bam, bai -> [s, h, bam, bai] }, by: [0, 1])
    )
    VCF_HOMALT(DEEPVARIANT.out.vcf)
    // homozygous k-mer peak of the child's Illumina k-mers (merfin -peak; also a QC histogram)
    MERYL_HISTOGRAM(ch_daughter_db, 'illumina_k21')
    ch_readmers = MERYL_HISTOGRAM.out.hist_peak.join(ch_daughter_db).map { s, _hist, peak, db -> [s, db, peak] }
    MERFIN_POLISH(
        VCF_HOMALT.out.vcf.combine(ch_readmers, by: 0)
            .map { s, h, fa, vcf, db, peak -> [s, h, fa, vcf, db, peak] }
    )
    BCFTOOLS_POLISH(MERFIN_POLISH.out.vcf)
    ch_final = BCFTOOLS_POLISH.out.assembly

    // ── Broadcast final assemblies to all downstream steps ───────────────────
    ch_final.multiMap { s, hap, fa ->
        seqkit:     [s, "final_${hap}", fa]
        inspector:  [s, hap, fa, child_hifi]
        merqury:    [s, hap, fa]
        syri:       [s, hap, fa]
        svim:       [s, hap, fa]
        rm:         [s, hap, fa]
        liftoff:    [s, hap, fa]
        hifi_aln:   [s, hap, fa, child_hifi]
        modbam_hifi: [s, hap, fa, child_hifi_modbam]
        modbam_ont:  [s, hap, fa, child_ont_modbam]
        cpg_asm:    [s, hap, fa]
        faidx:      [s, hap, fa]
        bwa:        [s, hap, fa, readFiles('child', 'illumina_r1'), readFiles('child', 'illumina_r2')]
        humas:      [s, hap, fa]
        liftover:   [s, hap, fa]
        diploid:    [s, hap, fa]
        t2t:        [s, hap, fa]
        trioeval:   [s, hap, fa]
        compleasm:  [s, hap, fa]
    }.set { ch_asm }

    // ── Step 5: Assembly statistics ──────────────────────────────────────────
    SEQKIT_STATS_FINAL(ch_asm.seqkit)

    // ── Step 6: Quality evaluation ───────────────────────────────────────────
    INSPECTOR(ch_asm.inspector, 'hifi')

    // Merqury: haplotype-aware QV using the child's Illumina k-mers
    // Collect both haplotype assemblies into a single [s, hap1_fa, hap2_fa] tuple
    ch_merqury_asm = ch_asm.merqury
        .groupTuple(by: 0)
        .map { s, haps, fas ->
            def i1 = haps.indexOf('hap1_paternal')
            def i2 = haps.indexOf('hap2_maternal')
            [s, fas[i1], fas[i2]]
        }
    MERQURY(ch_daughter_db, ch_merqury_asm, 21)

    // ── Step 7: SV calling vs CHM13v2 ────────────────────────────────────────
    // against CHM13 with centromeres, satellites and repeats >= 10 kb masked (paper)
    MASK_REF(file(params.chm13_ref, checkIfExists: true), file(params.chm13_censat, checkIfExists: true),
             file(params.chm13_rmsk, checkIfExists: true))
    SYRI(ch_asm.syri.combine(MASK_REF.out.fasta))
    SVIM_ASM(ch_asm.svim.combine(MASK_REF.out.fasta))

    // Merge as in the paper: per haplotype the SVs found by both tools (min_support 2), then both haplotypes
    // (min_support 1)
    ch_hap_vcfs = SYRI.out.vcf
        .mix(SVIM_ASM.out.vcf)
        .map { s, hap, vcf -> [[s, hap], vcf] }
        .groupTuple(by: 0, size: 2)
        .map { key, vcfs -> [key[0], key[1], vcfs, 2] }
    JASMINE_MERGE_HAP(ch_hap_vcfs)
    ch_merged_vcfs = JASMINE_MERGE_HAP.out.vcf
        .map { s, hap, vcf -> [s, vcf] }
        .groupTuple(by: 0)
        .map { s, vcfs -> [s, 'merged', vcfs, 1] }
    JASMINE_MERGE(ch_merged_vcfs)

    // ── Step 8: Repeat annotation ────────────────────────────────────────────
    REPEATMASKER_DB(file(params.dfam_partition_url), params.dfam_partition_md5)
    REPEATMASKER(ch_asm.rm, REPEATMASKER_DB.out.libdir)

    // ── Step 9: Gene annotation via LiftOff from CHM13 + Gencode ────────────
    // GENCODE is annotated on GRCh38, so genes are transferred from GRCh38 (not CHM13)
    LIFTOFF(ch_asm.liftoff, file(params.grch38_ref, checkIfExists: true), file(params.gencode_gtf, checkIfExists: true))
    LIFTOVER(ch_asm.liftover, file(params.grch38_ref, checkIfExists: true), file(params.gencode_gtf, checkIfExists: true))

    // ── Step 9b: Alpha-satellite HOR annotation of centromeres ──────────────
    HUMAS_HMMER(ch_asm.humas, file(params.humas_archive))

    // ── Step 10: HiFi reads on each haplotype (CRAQ) and final-assembly index ──
    WINNOWMAP2_HIFI(ch_asm.hifi_aln, 'hifi')
    SAMTOOLS_FAIDX(ch_asm.faidx)

    // ── Step 11: CpG methylation, only for samplesheet rows hifi_modbam / ont_modbam ──
    // HiFi CpG: tagged reads → minimap2 -y → pb-CpG-tools
    ALIGN_MODBAM_HIFI(ch_asm.modbam_hifi.filter { _s, _h, _fa, bams -> bams.size() > 0 }, 'hifi')
    PBCPG(ALIGN_MODBAM_HIFI.out.bam_bai.join(ch_asm.cpg_asm, by: [0, 1]))

    // ONT CpG: tagged reads → minimap2 -y → modkit pileup (--cpg needs the .fai)
    ALIGN_MODBAM_ONT(ch_asm.modbam_ont.filter { _s, _h, _fa, bams -> bams.size() > 0 }, 'ont')
    MODKIT(ALIGN_MODBAM_ONT.out.bam_bai.join(SAMTOOLS_FAIDX.out.fasta_fai, by: [0, 1]))

    // ── Step 12: CRAQ (HiFi + Illumina alignments) and Flagger (HiFi on the diploid assembly) ──
    BWA_MEM(ch_asm.bwa)
    CRAQ(
        WINNOWMAP2_HIFI.out.bam_bai.map { s, h, _rt, bam, bai -> [s, h, bam, bai] }
            .join(BWA_MEM.out.bam, by: [0, 1])
            .join(ch_asm.faidx, by: [0, 1])
            .map { s, h, hbam, hbai, sbam, sbai, fa -> [s, h, fa, hbam, hbai, sbam, sbai] }
    )
    ALIGN_DIPLOID(
        ch_asm.diploid.groupTuple(by: 0).map { s, haps, fas ->
            [s, fas[haps.indexOf('hap1_paternal')], fas[haps.indexOf('hap2_maternal')], child_hifi]
        }
    )
    FLAGGER(ALIGN_DIPLOID.out.bam)

    // ── Step 13: T2T status, phasing accuracy, gene completeness ─────────────
    T2T_STATUS(ch_asm.t2t, file(params.chm13_ref, checkIfExists: true))
    YAK_TRIOEVAL(ch_asm.trioeval.combine(ch_parent_yaks))
    COMPLEASM_DB(params.compleasm_lineage)
    COMPLEASM(ch_asm.compleasm, COMPLEASM_DB.out.db)

    // ── Step 14: one summary of every metric per haplotype, next to the paper's targets ──
    ch_report = T2T_STATUS.out.status.flatMap { s, h, st, sm -> [[s, ['t2t_status', h], st], [s, ['t2t_summary', h], sm]] }
        .mix(YAK_TRIOEVAL.out.trioeval.map { s, h, f -> [s, ['trioeval', h], f] })
        .mix(COMPLEASM.out.summary.map { s, h, f -> [s, ['compleasm', h], f] })
        .mix(TELOMERE_PATCH.out.report.map { s, h, f -> [s, ['telomeres', h], f] })
        .mix(INSPECTOR.out.results.map { s, h, d -> [s, ['inspector', h], d] })
        .mix(CRAQ.out.results.map { s, h, d -> [s, ['craq', h], d] })
        .mix(FLAGGER.out.results.map { s, _bed, sm -> [s, ['flagger', 'diploid'], sm] })
        .mix(MERQURY.out.merqury_out.flatten()
                .filter { f -> f.name.endsWith('.qv') || f.name.endsWith('.completeness.stats') }
                .map { f -> [child, [f.name.endsWith('.qv') ? 'merqury_qv' : 'merqury_completeness', 'diploid'], f] })
        .groupTuple(by: 0)
    SUMMARY_REPORT(ch_report)

    // ── Emit ─────────────────────────────────────────────────────────────────
    emit:
    pat_kmers          = ch_pat_kmers
    mat_kmers          = ch_mat_kmers
    pat_kmers_hpc      = ch_pat_kmers_hpc
    mat_kmers_hpc      = ch_mat_kmers_hpc
    daughter_k21       = ch_daughter_db
    hifiasm_fasta      = GFA_TO_FASTA.out.fasta
    polished_fasta     = NEXTPOLISH2.out.assembly
    verkko_fasta       = VERKKO.out.fasta
    gapclosed_fasta    = TGS_GAPCLOSER.out.assembly
    final_fasta        = ch_final
    craq               = CRAQ.out.results
    flagger            = FLAGGER.out.results
    humas_hmmer        = HUMAS_HMMER.out.bed
    t2t_status         = T2T_STATUS.out.status
    summary            = SUMMARY_REPORT.out.report
    assembly_fai       = SAMTOOLS_FAIDX.out.fasta_fai
    stats_raw          = SEQKIT_STATS_RAW.out.stats
    stats_final        = SEQKIT_STATS_FINAL.out.stats
    inspector          = INSPECTOR.out.results
    merqury            = MERQURY.out.merqury_out
    sv_merged          = JASMINE_MERGE.out.vcf.map { s, label, vcf -> [s, vcf] }
    annotation_rm      = REPEATMASKER.out.masked
    annotation_liftoff = LIFTOFF.out.gff3
    methylation_hifi   = PBCPG.out.cpg_bed
    methylation_ont    = MODKIT.out.cpg_bed
    versions           = MERYL_COUNT.out.versions.mix(
                           MERYL_DIFF_PAT.out.versions,
                           MERYL_DIFF_MAT.out.versions,
                           YAK_COUNT_TRIO.out.versions,
                           HIFIASM_TRIO.out.versions,
                           VERKKO.out.versions,
                           GFA_TO_FASTA.out.versions,
                           WINNOWMAP2_POLISH.out.versions,
                           NEXTPOLISH2.out.versions,
                           TGS_GAPCLOSER.out.versions,
                           SEQKIT_STATS_RAW.out.versions,
                           SEQKIT_STATS_FINAL.out.versions,
                           MINIMAP2_ASM_TO_REF.out.versions,
                           INSPECTOR.out.versions,
                           MERQURY.out.versions,
                           SYRI.out.versions,
                           SVIM_ASM.out.versions,
                           JASMINE_MERGE_HAP.out.versions,
                           JASMINE_MERGE.out.versions,
                           REPEATMASKER.out.versions,
                           LIFTOFF.out.versions,
                           WINNOWMAP2_HIFI.out.versions,
                           ALIGN_MODBAM_HIFI.out.versions,
                           ALIGN_MODBAM_ONT.out.versions,
                           PBCPG.out.versions,
                           MODKIT.out.versions,
                           YAK_TRIOBIN.out.versions,
                           TELOMERE_PATCH.out.versions,
                           WINNOWMAP2_DV.out.versions,
                           DEEPVARIANT.out.versions,
                           VCF_HOMALT.out.versions,
                           MERYL_HISTOGRAM.out.versions,
                           MERFIN_POLISH.out.versions,
                           BCFTOOLS_POLISH.out.versions,
                           BWA_MEM.out.versions,
                           CRAQ.out.versions,
                           ALIGN_DIPLOID.out.versions,
                           FLAGGER.out.versions,
                           HUMAS_HMMER.out.versions,
                           LIFTOVER.out.versions,
                           T2T_STATUS.out.versions,
                           YAK_TRIOEVAL.out.versions,
                           COMPLEASM.out.versions,
                           SUMMARY_REPORT.out.versions
                         )
}

include { MERYL_COUNT                              } from '../modules/kmer/meryl_count'
include { MERYL_COUNT_HPC                          } from '../modules/kmer/meryl_count_hpc'
include { MERYL_DIFFERENCE as MERYL_DIFF_PAT       } from '../modules/kmer/meryl_ops'
include { MERYL_DIFFERENCE as MERYL_DIFF_MAT       } from '../modules/kmer/meryl_ops'
include { MERYL_DIFFERENCE as MERYL_DIFF_PAT_HPC   } from '../modules/kmer/meryl_ops'
include { MERYL_DIFFERENCE as MERYL_DIFF_MAT_HPC   } from '../modules/kmer/meryl_ops'
include { MERYL_UNION                              } from '../modules/kmer/meryl_ops'
include { HIFIASM_TRIO                             } from '../modules/assembly/hifiasm'
include { VERKKO                                   } from '../modules/assembly/verkko'
include { GFA_TO_FASTA                             } from '../modules/utils/gfa_to_fasta'
include { TGS_GAPCLOSER                            } from '../modules/utils/tgs_gapcloser'
include { SAMTOOLS_FAIDX                           } from '../modules/utils/samtools_faidx'
include { SEQKIT_STATS as SEQKIT_STATS_RAW         } from '../modules/qc/seqkit_stats'
include { SEQKIT_STATS as SEQKIT_STATS_FINAL       } from '../modules/qc/seqkit_stats'
include { INSPECTOR                                } from '../modules/eval/inspector'
include { MERQURY                                  } from '../modules/polishing/merqury'
include { WINNOWMAP2 as WINNOWMAP2_HIFI            } from '../modules/polishing/winnowmap2'
include { WINNOWMAP2 as WINNOWMAP2_ONT             } from '../modules/polishing/winnowmap2'
include { WINNOWMAP2 as WINNOWMAP2_POLISH          } from '../modules/polishing/winnowmap2'
include { NEXTPOLISH2                              } from '../modules/polishing/nextpolish2'
include { PBCPG                                    } from '../modules/methylation/pbcpg'
include { MODKIT                                   } from '../modules/methylation/modkit'
include { SYRI                                     } from '../modules/sv/syri'
include { SVIM_ASM                                 } from '../modules/sv/svim_asm'
include { JASMINE_MERGE                            } from '../modules/sv/jasmine'
include { REPEATMASKER                             } from '../modules/annotation/repeatmasker'
include { LIFTOFF                                  } from '../modules/annotation/liftoff'

workflow COMBINED_ASSEMBLY {
    // Full T2T haplotype-resolved assembly: HiFi + ONT ultra-long + trio k-mers
    // Replicates Sarashetti et al. 2025 (bioRxiv 2025.07.12.664550)
    //
    // Polishing: NextPolish2 (HiFi k-mer correction) replaces paper's DeepVariant.
    // DeepVariant (bioconda) requires tensorflow-gpu — incompatible without CUDA.

    main:

    // ── Step 1: k-mer databases from Illumina reads (k=21) ──────────────────
    // Non-HPC: for Hifiasm (-1/-2 requires non-HPC space, hifiasm 0.16+ does NOT apply HPC internally)
    ch_kmer_samples = Channel.from([
        ['Father',   file(params.father_ill_r1),   file(params.father_ill_r2)],
        ['Mother',   file(params.mother_ill_r1),   file(params.mother_ill_r2)],
        ['Daughter', file(params.daughter_ill_r1), file(params.daughter_ill_r2)]
    ])
    MERYL_COUNT(ch_kmer_samples, 21)

    ch_father_db   = MERYL_COUNT.out.meryl_db.filter { it[0] == 'Father'   }
    ch_mother_db   = MERYL_COUNT.out.meryl_db.filter { it[0] == 'Mother'   }
    ch_daughter_db = MERYL_COUNT.out.meryl_db.filter { it[0] == 'Daughter' }

    // HPC-compressed: for Verkko (--hap-kmers requires k-mers in homopolymer-compressed space)
    ch_kmer_parents = Channel.from([
        ['Father', file(params.father_ill_r1), file(params.father_ill_r2)],
        ['Mother', file(params.mother_ill_r1), file(params.mother_ill_r2)]
    ])
    MERYL_COUNT_HPC(ch_kmer_parents, 21)

    ch_father_hpc = MERYL_COUNT_HPC.out.meryl_db.filter { it[0] == 'Father' }
    ch_mother_hpc = MERYL_COUNT_HPC.out.meryl_db.filter { it[0] == 'Mother' }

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

    // ── Step 3a: Hifiasm trio ────────────────────────────────────────────────
    ch_hifiasm_input = ch_pat_kmers
        .combine(ch_mat_kmers)
        .map { pat, mat ->
            ['Daughter',
             file(params.daughter_hifi),
             file(params.daughter_ont),
             pat, mat]
        }
    HIFIASM_TRIO(ch_hifiasm_input, params.hifiasm_hom_cov)

    // Convert haplotype GFAs to FASTA
    GFA_TO_FASTA(
        HIFIASM_TRIO.out.hap1_gfa.map { s, gfa -> [s, 'hap1_paternal', gfa] }
        .mix(HIFIASM_TRIO.out.hap2_gfa.map { s, gfa -> [s, 'hap2_maternal', gfa] })
    )

    // Quick stats on raw Hifiasm contigs
    SEQKIT_STATS_RAW(
        GFA_TO_FASTA.out.fasta.map { s, hap, fa -> [s, "hifiasm_trio_${hap}", fa] }
    )

    // ── Step 3c: Polish Hifiasm contigs with HiFi reads (NextPolish2) ────────
    // Align HiFi reads to raw contigs, then correct remaining errors
    WINNOWMAP2_POLISH(
        GFA_TO_FASTA.out.fasta.map { s, hap, fa ->
            [s, hap, fa, file(params.daughter_hifi)]
        },
        'hifi'
    )
    // NextPolish2: k-mer-based error correction using the aligned HiFi BAM
    NEXTPOLISH2(
        GFA_TO_FASTA.out.fasta
            .join(
                WINNOWMAP2_POLISH.out.bam_bai.map { s, hap, rt, bam, bai -> [s, hap, bam, bai] },
                by: [0, 1]
            )
            .map { s, hap, fa, bam, bai -> [s, hap, fa, bam, bai] }
    )

    // ── Step 3b: Verkko trio ─────────────────────────────────────────────────
    // Uses HPC k-mers: Verkko assembles in HPC space, --hap-kmers must match
    ch_verkko_input = ch_pat_kmers_hpc
        .combine(ch_mat_kmers_hpc)
        .map { pat, mat ->
            ['Daughter', 'combined',
             file(params.daughter_hifi),
             file(params.daughter_ont),
             pat, mat]
        }
    VERKKO(ch_verkko_input)

    // ── Step 4: Gap filling with ONT reads ───────────────────────────────────
    // Input: polished Hifiasm contigs (not raw GFA_TO_FASTA output)
    TGS_GAPCLOSER(
        NEXTPOLISH2.out.assembly.map { s, hap, fa ->
            [s, hap, fa, file(params.daughter_ont)]
        }
    )

    // ── Broadcast final assemblies to all downstream steps ───────────────────
    TGS_GAPCLOSER.out.assembly.multiMap { s, hap, fa ->
        seqkit:     [s, "gapclosed_${hap}", fa]
        inspector:  [s, hap, fa, file(params.daughter_hifi)]
        merqury:    [s, hap, fa]
        syri:       [s, hap, fa, file(params.chm13_ref)]
        svim:       [s, hap, fa, file(params.chm13_ref)]
        rm:         [s, hap, fa]
        liftoff:    [s, hap, fa]
        hifi_aln:   [s, hap, fa, file(params.daughter_hifi)]
        ont_aln:    [s, hap, fa, file(params.daughter_ont)]
        pbcpg_asm:  [s, hap, fa]
        modkit_asm: [s, hap, fa]
        faidx:      [s, hap, fa]
    }.set { ch_asm }

    // ── Step 5: Assembly statistics ──────────────────────────────────────────
    SEQKIT_STATS_FINAL(ch_asm.seqkit)

    // ── Step 6: Quality evaluation ───────────────────────────────────────────
    INSPECTOR(ch_asm.inspector, 'hifi')

    // Merqury: haplotype-aware QV using Daughter Illumina k-mers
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
    SYRI(ch_asm.syri)
    SVIM_ASM(ch_asm.svim)

    // Merge SV calls from both tools and both haplotypes
    ch_merged_vcfs = SYRI.out.vcf
        .mix(SVIM_ASM.out.vcf)
        .map { s, hap, vcf -> [s, vcf] }
        .groupTuple(by: 0)
    JASMINE_MERGE(ch_merged_vcfs)

    // ── Step 8: Repeat annotation ────────────────────────────────────────────
    REPEATMASKER(ch_asm.rm)

    // ── Step 9: Gene annotation via LiftOff from CHM13 + Gencode ────────────
    LIFTOFF(ch_asm.liftoff, file(params.chm13_ref), file(params.gencode_gtf))

    // ── Step 10: Methylation ─────────────────────────────────────────────────
    // HiFi CpG methylation: Winnowmap2 → pb-CpG-tools
    WINNOWMAP2_HIFI(ch_asm.hifi_aln, 'hifi')
    ch_pbcpg_input = WINNOWMAP2_HIFI.out.bam_bai
        .map    { s, hap, rt, bam, bai -> [s, hap, bam, bai] }
        .join   (ch_asm.pbcpg_asm, by: [0, 1])
    PBCPG(ch_pbcpg_input)

    // ONT CpG methylation: Winnowmap2 → modkit pileup
    WINNOWMAP2_ONT(ch_asm.ont_aln, 'ont')
    ch_modkit_input = WINNOWMAP2_ONT.out.bam_bai
        .map    { s, hap, rt, bam, bai -> [s, hap, bam, bai] }
        .join   (ch_asm.modkit_asm, by: [0, 1])
    MODKIT(ch_modkit_input)

    // ── Step 11: Index final assemblies ──────────────────────────────────────
    SAMTOOLS_FAIDX(ch_asm.faidx)

    // ── Emit ─────────────────────────────────────────────────────────────────
    emit:
    pat_kmers          = ch_pat_kmers
    mat_kmers          = ch_mat_kmers
    pat_kmers_hpc      = ch_pat_kmers_hpc
    mat_kmers_hpc      = ch_mat_kmers_hpc
    daughter_k21       = ch_daughter_db
    hifiasm_fasta      = GFA_TO_FASTA.out.fasta
    polished_fasta     = NEXTPOLISH2.out.assembly
    verkko_dir         = VERKKO.out.assembly_dir
    gapclosed_fasta    = TGS_GAPCLOSER.out.assembly
    assembly_fai       = SAMTOOLS_FAIDX.out.fasta_fai
    stats_raw          = SEQKIT_STATS_RAW.out.stats
    stats_final        = SEQKIT_STATS_FINAL.out.stats
    inspector          = INSPECTOR.out.results
    merqury            = MERQURY.out.merqury_out
    sv_merged          = JASMINE_MERGE.out.vcf
    annotation_rm      = REPEATMASKER.out.masked
    annotation_liftoff = LIFTOFF.out.gff3
    methylation_hifi   = PBCPG.out.cpg_bed
    methylation_ont    = MODKIT.out.cpg_bed
    versions           = MERYL_COUNT.out.versions.mix(
                           MERYL_DIFF_PAT.out.versions,
                           MERYL_DIFF_MAT.out.versions,
                           HIFIASM_TRIO.out.versions,
                           VERKKO.out.versions,
                           GFA_TO_FASTA.out.versions,
                           WINNOWMAP2_POLISH.out.versions,
                           NEXTPOLISH2.out.versions,
                           TGS_GAPCLOSER.out.versions,
                           SEQKIT_STATS_RAW.out.versions,
                           SEQKIT_STATS_FINAL.out.versions,
                           INSPECTOR.out.versions,
                           MERQURY.out.versions,
                           SYRI.out.versions,
                           SVIM_ASM.out.versions,
                           JASMINE_MERGE.out.versions,
                           REPEATMASKER.out.versions,
                           LIFTOFF.out.versions,
                           WINNOWMAP2_HIFI.out.versions,
                           WINNOWMAP2_ONT.out.versions,
                           PBCPG.out.versions,
                           MODKIT.out.versions
                         )
}

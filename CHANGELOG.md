# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [Unreleased]

### Added
- Recruitment of small RECON families, through the new RecruitFamilies program.
  It is on by default; -no-recruit turns it off. After RECON in each round, the
  families too small to use (3 members up to the family size cutoff) are taken
  as seeds. Each seed's consensus is searched against a random
  genome sample three times the size of the round's sample (300 Mb at most),
  masked with TRFMask and the library found so far, the round's own families
  included. A seed that gathers more
  copies than the cutoff becomes a family, named rnd-#_family-9#######, with
  "Recruited Loci = N" in its header where RECON's families have "Recon Family
  Size". These are mostly families the next round would have found. The work and
  its log are in the round's recruit/ directory. If RecruitFamilies fails the
  round carries on without it.
- Each RECON round writes msps.kdiv beside msps.out: the Kimura divergence and
  the CpG-adjusted Kimura divergence of every alignment, one line per msps.out
  line and in the same order. msps.out itself is unchanged, and nothing reads
  the new file yet.
- -organelles <fasta>: organelle sequences for the -LTRStruct merge with
  ltr-forage. BuildDatabase now also lists the sequences that look like
  organelle genomes in <database>.organelles: those named chrM, ChrC, MT, Mt,
  MtDNA, Pt or Cp, and those whose name or description mentions a mitochondrion,
  chloroplast, plastid, apicoplast, kinetoplast or plasmid. A sequence named
  with a bare "M" or "C" is not assumed to be an organelle.
- generateSeedAlignments.pl records a ConsCmp line in each seed alignment giving
  the substitutions, insertions, deletions and ambiguous positions between the
  consensus called from the alignment and the consensus RepeatMasker used. With
  -consensi the comparison runs over the full length of the library sequence.
  Without it the script warns and falls back to the reference sequence of the
  multiple alignment, which covers only the consensus positions the instances
  aligned to.
- Support for the 3.x series of RMBlast, which searches FASTA files directly and
  ships no makeblastdb, blastdbcmd or blastdb_aliastool. RepeatModeler now prepares
  search subjects through RepeatMasker's search engine objects and needs
  RepeatMasker 4.2.5 or higher; configure checks for it.
- TwoBitDB.pm, a read-only SeqDBI implementation over a UCSC 2bit file.
- DFAM_CURATOR_DIR, the directory holding the dfam-curator programs (its
  te-composer, 0.6.8 or higher). configure prompts for it and RepeatModeler
  prints its version in the startup banner.
- LTR_FORAGE_DIR and SUFR_DIR, the directories holding ltr-forage (0.2.0 or
  higher; a release's bin/ directory) and sufr (0.8.0 or higher), for the LTR
  structural pipeline. configure prompts for both and checks their versions, and
  the startup banner prints them with -LTRStruct.

### Changed
- LTRPipeline runs ltr-forage's family-library driver (ltr_library.py) in place
  of GenomeTools LTRharvest, LTR_retriever, MAFFT, NINJA and CD-HIT. Each family
  has one LTR model and one internal model. Each model gets a seed alignment of
  its genome copies, with the model as the RF line. It writes <input>-ltrs.tsv
  mapping each ltr-1_family-# to its ltr-forage model and class. It needs
  ltr-forage, sufr, te-composer (0.6.8 or higher, for the seed alignments), nail
  and MMseqs2.
- LTRPipeline needs ltr-forage 0.2.0 or higher, which reads sufr 0.8.0's index
  format and turns each model to its element's coding strand. Its protein
  profiles default to ltr-forage's own (data/TEdomains.hmm), not a TEfam.hmm in
  Libraries/. -debug also keeps ltr_library.py's intermediate files.
- RepeatModeler merges the LTRPipeline families differently. It no longer clusters with cd-hit-est. Instead:
    - A RepeatScout/RECON family is dropped when it aligns to a single
      ltr-forage model at 80% identity or better over 80% of the shorter of the
      two. This is the cd-hit rule applied pair by pair.
    - A RepeatScout/RECON family is dropped when organelle sequence covers 80% of
      it.
    - After RepeatClassifier, an ltr-forage model it did not call LTR keeps
      ltr-forage's class.
    - A RepeatScout/RECON family it did not call LTR takes the class of the
      ltr-forage model covering most of it, when ltr-forage models cover 50% of
      it, or 20% if it is Unknown.
  The decisions are in ltr-merge.tsv in the working directory.
  On rice (MSU7, Jiang 6.9 curated annotation, LTR masking, sensitivity /
  precision) this scored 95.75 / 97.12. ltr-forage alone scored 93.63 / 98.42 and
  RepeatScout/RECON alone 67.17 / 96.67. Pre-masking the RepeatScout/RECON
  samples with ltr-forage families did worse (93.67 / 97.56).
  The merge searches use the 20p<GC>g matrix for the subject's GC and
  rmblastn gap 24/6, as ltr-forage's searches do; the 20p35g-20p53g matrices are
  now in Matrices/ncbi/nt. With 20p41g and gap 20/5, rice scored 1.3 points lower,
  because divergent internals fell under the 70% coverage identity.
- RepeatModeler and LTRPipeline build each family's consensus with te-composer
  rather than the Refiner script, through the new RepeatUtil::refineFamily.
  te-composer runs its own genome extension, so refineFamily no longer calls
  RAMExtend. It writes the same two files the rest of the pipeline reads,
  <family>.fa.refiner_cons and <family>.fa.refiner.stk, and the seed alignments
  now carry te-composer's provenance in their ** lines. Refiner is still in the
  distribution but nothing calls it.
- refineFamily hands te-composer a Smitten identifier for each instance
  (gi|1:112772-112877_-) in place of the range RepeatModeler and LTR_Retriever
  each wrote into the defline their own way. It measures the range against the
  sequence it labels, so the length te-composer looks up in the genome is the
  length of the sequence it was given.
- generateSeedAlignments.pl filters families while parsing the alignment file,
  so whole-genome input with -families no longer loads or validates every
  alignment. Instance selection stops scanning once the sample budget and
  coverage depth are met.
- BuildDatabase writes <name>.2bit and <name>.translation instead of an NCBI BLAST
  database. RepeatModeler converts a database from an earlier release on first use
  when it can find blastdbcmd, and otherwise asks for BuildDatabase to be rerun.
- The 2bit format stores A, C, G, T and N only, so BuildDatabase records every
  other IUB ambiguity code as N. The NCBI database preserved them. RepeatModeler
  already treated ambiguous bases as N when sampling and never aligned the genome
  directly, so the analysis sees the same bases it did before.
- Sample blocks are now listed in the order the sequences appear in the database
  rather than in the order blastdbcmd returned them, which was hash order.
  A run with -srand on a genome of more than one sequence therefore draws a
  different sample than the same seed drew under earlier releases, and its
  families may differ accordingly. Single-sequence genomes are unaffected.
- RMBLAST_DIR is checked for rmblastn and dustmasker only.
- Environment overrides such as REPEATMASKER_DIR now apply to the module search
  path as well as to the run-time configuration.
- sampleDB-N.fa.masked is written in input order, so it no longer changes between
  runs.
- The wrappers/ directory of NCBI tool shims is gone.
- The first-stage filter for RepeatScout consensi now runs inside RepeatModeler
  rather than through RepeatScout's filter-stage-1.prl, and calls TRF with a
  maximum period of 2000 instead of 500. Satellites with repeat units between
  500 and 2000 bp were passing the filter and reaching Refiner as families of
  overlapping 20 kb windows. The thresholds and counting are otherwise the
  script's. The per-round log is now repeatscout-filter.log.

### Removed
- Support for the 2.x series of RMBlast. RepeatModeler needs RMBlast 3.0.9 or
  higher; configure, RepeatModeler and RecruitFamilies check the version and stop
  with a message when it is older.
- GENOMETOOLS_DIR, LTR_RETRIEVER_DIR, MAFFT_DIR, NINJA_DIR and CDHIT_DIR, with
  the LTRharvest/LTR_retriever pipeline, the cd-hit-est merge of its families and
  its need for a perl built with threads. util/ClusterPartialMatchingSubs.pl
  finds cd-hit through the CDHIT_DIR environment variable or PATH.
- NCBIBLAST_DIR. Only converting a database an earlier release built needs an
  NCBI BLAST+ program (blastdbcmd), which RepeatModeler looks for in RMBLAST_DIR
  and then on PATH.

### Fixed
- The same genome bases could reach the consensus builder as two instances of
  one family. Both cases are now resolved before the instances are written:
    - RepeatScout reports a seed occurrence plus its extension, so the ranges
      of neighbouring copies in a tandem array overlap. Where two instances of
      a family overlap, the longer is kept and the other dropped.
    - RECON can define two overlapping elements over one copy and place both in
      the same family. They are joined into one instance when on the same
      strand; otherwise the longer is kept. The family size cutoff still uses
      RECON's own element count.
  On hg38 and dm6 runs this removed 0.1-1.7% of RepeatScout instances and 0.5-9%
  of RECON instances, and under 1% of the distinct genome bases the instances
  covered. Families built from tandem arrays change the most.
- generateSeedAlignments.pl marked the wrong alignment as invalid when a range
  failed the assembly check, because it indexed the failures by their position
  in the twoBitToFa output rather than in the parsed alignments. Failures are
  now keyed by range. The script also stops if twoBitToFa exits with an error
  instead of passing the unchecked remainder.
- generateSeedAlignments.pl left the N and CpG columns of -outTable empty
  instead of writing zero, because Perl's s/// returns the empty string
  rather than zero when it matches nothing.
- generateSeedAlignments.pl wrote an empty assembly name into the Stockholm
  CC and ** lines, treated the last non-outlier copy as an outlier, computed the
  third divergence quartile as int(n/4)*3, and took the consensus length from
  the first alignment seen rather than the most frequently reported one.
- Batch grouping in the all-vs-other search read the length of an arbitrary
  sequence instead of the batch's first sequence.
- Ambiguous-base counts for sample blocks were shifted by one base.
- Version detection accepted only the "rmblastn: 2.x.y+" output shape.

## [2.0.9]

### Added
- FamDB is now a dependency of RepeatModeler and has been updated to support Dfam 4.0

### Changed
- Configure now logs without screen clearing making it easier to debug problems.
- RepeatClassifier is now responsible for querying and caching reference 
  libraries from FamDB.

### Fixed
- Bug that caused RepeatModeler to fail when used with the older RECON 1.08 release.
  Github Issue #312

## [2.0.8]

### Added
- Support for makeblastdb partitioning of large genomes (e.g. `*.00.nsq`).
- Long format support in 2bit files for large genomes.
- Catch for older versions of RepeatScout.
- Support for RECON 1.10.

### Fixed
- RepeatModeler/Refiner was not processing consensus extensions properly in 2.0.7
  and in some cases was concatenating forward and reverse strand sequences together,
  adding noise to seed alignments and consensus calls.

## [2.0.7]

### Added
- RepeatAfterMe auto-extension step to Refiner, applied to both RepeatScout and
  RECON generated family models.
- RepeatClassifier now checks for a complete Dfam FamDB database.
- New redundancy filter applied to RepeatScout families.

### Changed
- Lowered masking score threshold to reduce rediscovery.

### Fixed
- Bug with the recoverDir round detection logic.

## [2.0.6]

### Added
- MultAln: new API for calculating Kimura divergence.
- MultAln: new API for slicing operations on MSA.
- MultAln: switch to Smitten V2 for default STK output.
- MultAln: improvements to the Linup reporting format.
- Refiner reorganization for future extension algorithm.

### Changed
- Updated to RepeatScout 1.0.7, which reports extended seed coordinates, reducing
  complexity when searching for exemplars using the consensus sequence.
- Reduced the minimum family instances for RepeatScout families.

### Fixed
- Bug that caused RepeatClassifier to run with only one thread in the last release.
- Bug that caused some RepeatScout-derived exemplars to be reported on the wrong strand.
- Long sequence identifiers from LTR_retriever that altered names longer than 13
  characters are now isolated correctly.
- Fixes for LTR_retriever changes in TRF parameter.

## [2.0.5]

### Added
- `-long` option to `faToTwoBit` to support larger genomes.

### Fixed
- Bug that caused failures in "absolute" reproducibility. Prior to this release,
  use of `-srand` would not guarantee that `consensi.fa.classified` and
  `families-classified.stk` were identical in sequence and sequence order across
  runs. Secondary sorts were added to guarantee a fixed sort order among equally
  scoring results. **Note:** This change applies only to results generated with
  this version and future releases.

## [2.0.4]

### Added
- New `threads` option replacing the `pa` (parallel batches) option, mapping
  directly to the maximum number of threads the program will attempt to use.
- Support for RepeatMasker 4.1.4 and RMBlast 2.13.0 parallel query feature.
- Larger default sample sizes enabled by speed improvements; original sampling
  strategy selectable with the new `quick` option.

### Changed
- Improved gathering of RepeatScout exemplars for building seed alignments.
- Parallelized and improved masking between rounds for faster runs and fewer
  rediscoveries.
- ABBlast is no longer supported.

### Fixed
- Several visual artifacts in the `viewMSA.pl` HTML visualization.

## [2.0.3]

### Added
- Program now generates a logfile in the working directory named
  `<seqfile>-rmod.log`, containing the random seed number and high-level run
  stats for use when reporting problems.

### Fixed
- Problem with orientation/coordinates in Stockholm output format that affected
  a subset of sequences.
- Bug affecting the trim functions of the Linup tool.

## [2.0.2]

### Added
- First release of a set of manual curation tools for use with de-novo generated
  TE libraries.
- `generateSeedAlignments.pl` to generate Dfam-compatible seed alignments given a
  consensus-based TE library and RepeatMasker output.

### Fixed
- Bug in N50 calculation.
- Ruzzo-Tompa maximal scoring subsequences implementation.
- Various small bugfixes.

## [2.0.1]

### Added
- Version of each dependency is now printed in the log.

### Fixed
- Workaround for a bug introduced in NCBI Blast 2.10.0 with version 5 databases.
- RepeatScout in rare cases generates models for very long-period satellites, causing
  Refiner to produce large numbers of off-diagonal alignments; these cases are now
  filtered out.

## [2.0]

### Added
- Container releases (Docker and Singularity).
- Code to remove excess temporary files from the `RM_` directory after they are no
  longer needed.

### Changed
- Seed alignments and consensus sequences previously contained stretches of N's due
  to TRF masking; original genomic sequences are now used instead, preserving
  low-complexity regions in the final consensus.
- Batching system refactored to improve handling of short input sequences common in
  early assemblies or low-coverage genome projects.
- TRF interface refactored to eliminate a major performance bottleneck in the
  simple/tandem repeat masking step.

### Fixed
- Stockholm sequence coordinates did not consistently show strandedness via
  coordinate reversal.
- Temporary file generation in `BuildDatabase` did not use a unique filename,
  risking race conditions when two `BuildDatabase` processes ran in the same
  directory simultaneously.
- Bug that caused some TE families to be labeled with the RepeatMasker
  internal-use label "buffer".
- TRF masking of input sequences caused some low-complexity sequences to
  incorrectly match TE library sequences.
- Conflict resolution often let a lower-scoring match define the class for a family.

## [1.0.11]

### Fixed
- Avoid bailing if Refiner could not produce a consensus from the family sequence set.

## [1.0.10]

### Fixed
- Bug that caused RepeatModeler to exit if no new repeats were detected after
  round 2. This may occur with small sample sizes or repeat-poor sequence sets and
  does not necessarily mean repeats will be absent in later rounds.

## [1.0.9]

### Added
- Random number generator seed is now printed at the start of a run, enabling
  exact reproduction of genome samples via the `-srand ####` flag in future runs.
- Final output files are now placed in the same directory as the input database.
- Additional output file containing the seed alignment for each discovered family,
  stored in a Dfam-compatible Stockholm file. New output files are named
  `<database_name>-families.fa` and `<database_name>-families.stk`.
- Support for Dfam_consensus built into this release. Utilities
  `dfamConsensusTool.pl` and `renameIds.pl` are available in the `util/` directory.

## [1.0.8]

### Added
- New `-recoverDir <dir>` option allowing RepeatModeler to restart where it left
  off after a failure.
- BLAST searches can now be run in parallel on shared-memory multiprocessor
  machines via the new `-pa #` option.

## [1.0.7]

### Added
- Support for RMBlastn version 2.2.27.
- `TRFMask` updated to work with the new RepeatMasker 4.0 release.
- New `viewMSA.pl` utility.

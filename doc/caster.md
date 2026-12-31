# Coalescence-aware Alignment-based Species Tree EstimatoR (CASTER)

[<img src="../misc/CASTER.png" width="500"/>](../misc/CASTER.png)

Genome-wide data have the promise of dramatically improving phylogenetic inferences. Yet, inferring the true phylogeny remains a challenge, mainly because the evolutionary histories of different genomic regions differ. The traditional concatenation approach ignores such differences, resulting in both theoretical and empirical shortcomings. In response, many discordance-aware inference methods have been developed. Yet, all have their own weaknesses. Many methods rely on short recombination-free genomic segments to build gene trees and thus suffer from a lack of signals for gene tree reconstruction, resulting in poor species tree. Some methods wrongly assume that the rate of evolution is uniform across the species tree. Yet, others lack enough scalability to analyze phylogenomic data.

We introduce a new site-based species tree inference method that seeks to address these challenges without reconstructing gene trees. Our method, called CASTER (Coalescence-aware Alignment-based Species Tree EstimatoR), has two flavors: CASTER-site and CASTER-pair. The first is based on patterns in individual sites and the second is based on pairs of sites.

CASTER has several outstanding features:
1. CASTER introduces two new optimization objectives based on genomic site patterns of four species; we show that optimizing these objectives produces two estimators: CASTER-site is statistically consistent under MSC+F84 model while allowing mutation rate to change across sites and across species tree branches; CASTER-pair is statistically consistent under MSC+LM model under further assumptions.
2. CASTER comes with a scalable algorithm to optimize the objectives summed over all species quartets. Remarkably, its time complexity is linear to the number of sites and at most quasi-quadratic with respect to the number of species.
3. CASTER can handle multiple samples per species, and CASTER-site specifically can work with allele frequencies of unphased multiploid.
4. CASTER is extremenly memory efficent, requiring <1 byte per SNP per sample

Under extensive simulation of genome-wide data, including recombination, we show that both CASTER-site and CASTER-pair out-perform concatenation using RAxML-ng, as well as discordance-aware methods SVDQuartets and wASTRAL in terms of both accuracy and running time. Noticeably, CASTER-site is 60 - 150X faster than the alternative methods. It reconstructs an Avian tree of 51 species from aligned genomes with 254 million SNPs in only 3.5 hours on an 8-core desktop machine with 32 GB memory. It can also reconstruct a species tree of 201 species with approximately 2 billion SNPs using a server of 256 GB memory.

Our results suggest that CASTER-site and CASTER-pair can fulfill the need for large-scale phylogenomic inferences.

## Publication

Chao Zhang, Rasmus Nielsen, Siavash Mirarab, CASTER: Direct species tree inference from whole-genome alignments. Science (2025) https://www.science.org/doi/10.1126/science.adk9688

## Notice

This executable implements **CASTER-site**; CASTER-pair is not included in ASTER2 and remains available in the ASTER package. Since the two flavors assume different models, please run both and choose the result that makes more sense if you can.

## Advanced options

The species tree is found by stepwise addition of taxa followed by an SPR search. The number of placement rounds is controlled by `-r` (initial rounds, 8 by default) and `-s` (subsequent rounds, 8 by default):

```
bin/caster -r 16 -s 16 -i INPUT_FILE -o OUTPUT_FILE
```

Guide trees can be supplied to restrict or speed up the search:

```
bin/caster -g GUIDE_TREES_IN_NEWICK_FORMAT -i INPUT_FILE -o OUTPUT_FILE
```

Internal branches can carry an annotation computed by `-u`, and branch lengths an annotation computed by `-l`:

* `sbb` - SPR block bootstrap (default for `-u`)
* `lbb` - local block bootstrap
* `qs` - quartet score
* `cu` - coalescent unit length (default for `-l`)
* `none`, or `verbose` (for `-u` only) - no annotation, or report every quantity

```
bin/caster -u lbb -l cu -i INPUT_FILE -o OUTPUT_FILE
```

Mutation-rate parameters are estimated from local alignment blocks. `--chunk` sets the maximum number of sites per block (10000 by default); smaller blocks accommodate more heterogeneity at a higher computational cost:

```
bin/caster --chunk 500 -i INPUT_FILE -o OUTPUT_FILE
```

To root the estimated tree at a given outgroup, use `--root`:

```
bin/caster --root YOUR_OUTGROUP -i INPUT_FILE -o OUTPUT_FILE
```

# Documentations
- The rest of this documentation file
- Forums (feel free to ask questions or ask for help running ASTER2):
  - [User group discussions](https://groups.google.com/forum/#!forum/aster-users)
  - [ASTER2 issues page](https://github.com/chaoszhang/aster2/issues)
  - QQ group: 130635706

## Bug Reports
Contact ``chaozhang@pku.edu.cn``, [``aster-users@googlegroups.com``](https://groups.google.com/forum/#!forum/aster-users), or post on [ASTER2 issues page](https://github.com/chaoszhang/aster2/issues).

# INSTALLATION
```
make
```

# STOP!
Please make sure you removed paralogous alignment regions using `RepeatMasker` or alike. This will improve the accuracy of CASTER on biological datasets!

# INPUT
* The input is recommended to be a single Phylip file or vertically concatenated Phylip files in one file.
* The input can also be a single MSA in Fasta format.
* The input can also be a text file containing a list of Fasta files (one file per line).
* The input file(s) can have missing taxa and multiple speciesmen/copies per taxon.

Examples:

Single Phylip file:
```
4 3
taxon_A AAA
taxon_C CCC
taxon_G GGG
taxon_T TTT
```

Multiple Phylip files concatenated, multiploid (if using `CASTER-pair`, genes must be phased; if using `CASTER-site`, you can arbitrarily phase them):
```
6 3
taxon_A AAA
taxon_A AAA
taxon_A AAA
taxon_A AAA
taxon_C CCC
taxon_C CCC
4 2
taxon_A AA
taxon_A AA
taxon_T TT
taxon_T TT
```

Single Fasta file, multiple speciesmen:
```
>taxon_A
AAA
>taxon_A
ACA
>taxon_C
CCC
>taxon_G
GGG
>taxon_T
TTT
```
Mapping file:
```
alias_A1 taxon_A
alias_A2 taxon_A
```

Multiple Fasta file:
```
gene1.fasta
gene2.fasta
```
In `gene1.fasta`:
```
>taxon_A
AAA
>taxon_C
CCC
>taxon_G
GGG
>taxon_T
TTT
```
In `gene2.fasta` (order can change, fasta files can have missing taxa):
```
>taxon_C
CC
>taxon_A
AA
>taxon_T
TT
```

Notice: only `CASTER-site` works on unphased SNPs, you can translate VCF files into Fasta (or Phylip) in the following way.

VCF:
```
taxon_A
A/A/C/T
A/A/G/G
```
Fasta (order and phasing do not matter):
```
>taxon_A
AA
>taxon_A
AA
>taxon_A
CG
>taxon_A
TG
```

## Mapping file
ASTER2 assumes that taxon names in the input are consistent throughout.
Otherwise, it will treat them as different taxa, unless you provide a mapping file.
The mapping file should be a text file where each line contains an alias followed by a taxon name, separated by a space or tab. For example:
```
alias_A1 taxon_A
alias_A2 taxon_A
alias_B1 taxon_B
alias_B2 taxon_B
alias_B3 taxon_B
...
```
ASTER2 will internally replace all occurrences of aliases with corresponding taxon names.
If an alias in the mapping file does not appear in the input, it will be ignored.
A mapping file is also useful when you don't want to use the original taxon names in the input as taxon names in the output.
A mapping file is convient when you have multiple speciesmen per taxon and you want to specify which speciesmen belong to which taxa.

# OUTPUT
The output in is Newick format and gives:
* the species tree topology
* branch supports measured as SPR block bootstrap supports by default (>70.0 means good)
* It can also annotate branches with other quantities, such as quartet scores and bootstraps for all three topologies.

# EXECUTION
ASTER2 currently has no GUI. You need to run it through the command-line. In a terminal/PowerShell, go to the directory (location) where you have downloaded ASTER2 and issue the following command:

```
bin/caster
```

This will give you a list of options available. If you are using Windows, please replace `bin/caster` with `.\exe\caster.exe`.

To find the species tree with input from in a file called `INPUT_FILE`, use:
```
bin/caster -i INPUT_FILE
```

For example if you want to run `caster` with input `example/alignment.phylip`, then run

```
bin/caster -i example/alignment.phylip
```

The results will be outputted to the standard output. To save the results in a file use the `-o OUTPUT_FILE` option:
```
bin/caster -i INPUT_FILE -o OUTPUT_FILE
```

```
bin/caster -i example/alignment.phylip -o example/alignment.phylip.stree
```

When using a mapping file, add `-a MAPPING_FILE`:
```
bin/caster -a MAPPING_FILE -i INPUT_FILE -o OUTPUT_FILE 
```

ASTER2 supports multi-threading. To run program with 4 threads, add `-t 4`:

```
bin/caster -t 4 -i INPUT_FILE -o OUTPUT_FILE
```

ASTER2 also allows rooting at an given outgroup taxon:

```
bin/caster --root YOUR_OUTGROUP INPUT_FILE
```

# CHANGE LOG
v2.6.3 - 2026-12-31:
  * StepwiseColorPlacement: Chao Zhang - Move leaf vector into color instruction captures
  * StepwiseColorQuadripartitionScore: Chao Zhang - Move leaf vector into color instruction captures
  * Newick: Chao Zhang - Split Newick parser into a delegating wrapper and ai_maintained implementation
  * logSPR: Chao Zhang - Move leaf vector into color instruction captures
  * logSPR: Chao Zhang - Replace spr_prune node attributes with prunedNode pointer
  * AlignmentParser: Chao Zhang - Fix namespace typo aligment_utilities -> alignment_utilities
  * AlignmentParser: Chao Zhang - Split AlignmentParser into a delegating wrapper and ai_maintained implementation

v2.6.2 - 2026-12-30:
  * AnnotatedBinaryTree: Chao Zhang - Guard regraftRoot against empty trees
  * StepwiseColorPlacement: Chao Zhang - Batch backbone placements in optimalPlacements
  * logSPR: Chao Zhang - Guard optimalSpr44 against trees with at most one leaf
  * TwoStepPlacement: Chao Zhang - Batch backbone branch placement for query taxa
  * ConstrainedDP: Chao Zhang - Deduplicate transitions with canonical child hashes
  * AnnotatedBinaryTree: Chao Zhang - Print generic score_t attributes in verbose Newick output
  * AlignmentParser: Chao Zhang - Handle CRLF and blank lines in PHYLIP/FASTA/list input, add file open checks
  * Color: Chao Zhang - Use auto-selected counter type in caster-dist
  * Color: Chao Zhang - Add nibbleAt fast path for bool taxon counts
  * optimization_algorithm::Procedure: Chao Zhang - Report missing/unknown/duplicate species in guide trees
  * optimization_algorithm::Procedure: Chao Zhang - Fix ThreadPool3 parameter in ST_NNI_ST and ST_SPR44_ST
  * Newick: Chao Zhang - Read multi-line and multi-tree Newick files by splitting on top-level semicolons

v2.6.1 - 2026-12-29:
  * Color: Chao Zhang - Hoist F84 weights and select counter type from a single alignment scan
  * AlignmentParser: Chao Zhang - Fix phylip whitespace parsing and fasta tab names
  * Task: Chao Zhang - Replace busy-wait with atomic wait/notify
  * AlignmentParser: Chao Zhang - Configure read buffer before opening file and reserve ambiguity buffer
  * Task: Chao Zhang - Clamp thread count to at least one
  * main: Chao Zhang - Reject zero thread count
  * Color: Chao Zhang - Pack bool taxon counts 4 bits per array in VecArr4
  * AnnotatedBinaryTree: Chao Zhang - Add verbose support annotation output
  * AnnotatedBinaryTree: Chao Zhang - Add taxon lookup and rerootAtTaxon for --root
  * AnnotatedBinaryTree: Chao Zhang - Deep copy on copy/assign, shallow move
  * main: Chao Zhang - Validate --root outgroup and reroot output tree
  * main: Chao Zhang - Support verbose support annotation output
  * logSPR: Chao Zhang - Clear RMQ tables and remove unreachable regraft recursion
  * LocalBlockBootstrap: Chao Zhang - Zero-allocation flat block bootstrap data
  * logSPR: Chao Zhang - Batch cached SPR44 scoring instructions
  * logSPR: Chao Zhang - Cache bootstrap value pointers in SPR44 support
  * logSPR: Chao Zhang - Skip unrooted no-op regraft targets in SPR44 bootstrap support
  * SPR44BlockBootstrap: Chao Zhang - Zero-allocation flat block bootstrap data

v2.6.0 - 2026-11-02:
  * CoalescentUnitLengthCASTER: Chao Zhang - Coalescent unit length from length-weighted quartet scores (CASTER series)
  * CoalescentUnitLength: Chao Zhang - Coalescent unit branch length from quartet concordance

v2.5.2 - 2026-10-29:
  * main: Chao Zhang - Supporting annotations

v2.5.1 - 2026-10-19:
  * logSPR: Chao Zhang - memory efficiency improvements by DeepSeek
  * logQuadripartitionSupportSPR: Chao Zhang - memory efficiency improvements by DeepSeek
  * SPR44BlockBootstrap: Chao Zhang - memory efficiency improvements by DeepSeek

v2.5.0 - 2026-10-16:
  * logSPR: Yujie Wang - add spr
  * logQuadripartitionSupportSPR: Yujie Wang - add quardripartition support for spr
  * SPR44BlockBootstrap: Yujie Wang - First version

v2.4.0 - 2026-10-15:
  * Newick: Chao Zhang - AI generated Newick parser, printing error messages when throwing exceptions
  * main: Chao Zhang - Adding guide tree support

v2.3.12 - 2026-10-06:
  * BranchAnnotations: Chao Zhang - Refactoring

v2.3.11 - 2026-09-03:
  * QUADRIPARTITION_SUPPORT_POSTPROCESS: Chao Zhang - Supporting post-processing
  * BRANCH_SUPPORT: Chao Zhang - Compatible for support annotation

v2.3.10 - 2026-06-25:
  * AlignmentParser: Chao Zhang - Fix buffer bug

v2.3.9 - 2026-06-14:
  * TaxonOrderGenerator: Chao Zhang - Compatible for order prioritizing
  * optimization_algorithm::Procedure: Chao Zhang - Compatible for order prioritizing
  * TAXON_ORDER_PRIORITIZING: Chao Zhang - Compatible for order prioritizing

v2.3.8 - 2026-03-17:
  * ChangeLog: Chao Zhang - Fix negative verbose

v2.3.7 - 2026-03-02:
  * main: Chao Zhang - Allowing no support for quad score undefined
  * STEPWISE_COLORABLE: Chao Zhang - Signiture change of constructor and data.nElements()

v2.3.6 - 2026-02-26:
  * StepwiseColorPlacement: Chao Zhang - Supporting elementClearAndSetTaxonColor
  * StepwiseColorQuadripartitionScore: Chao Zhang - Supporting elementClearAndSetTaxonColor & setQuadripartitionMode
  * optimization_algorithm::Procedure: Chao Zhang - Compatible for no NNI implementation
  * TwoStepPlacement: Chao Zhang - Compatible for no NNI implementation

v2.3.5 - 2026-02-25:
  * ChangeLog: Chao Zhang - Fix formating

v2.3.4 - 2026-02-24:
  * InputParser: Chao Zhang - Add printing documentation function

v2.3.3 - 2026-02-13:
  * AlignmentParser: Chao Zhang - Speeding up preprocess
  * main: Chao Zhang - Add time in logs
  * optimization_algorithm::Procedure: Chao Zhang - Switch to sequential subsample

v2.3.2 - 2026-02-12:
  * Task: Chao Zhang - Reorder executions for better cache hits

v2.3.1 - 2026-02-08:
  * Driver: Chao Zhang - Adding more type support
  * main: Chao Zhang - Add --root option

v2.3.0 - 2026-02-07:
  * LocalBlockBootstrap: Chao Zhang - First version

v2.2.0 - 2026-02-05:
  * TwoStepPlacement: Chao Zhang - Initial version

v2.1.1 - 2026-02-04:
  * DriverHelper: Chao Zhang - Little code refactoring, no functional change
  * StepwiseColorQuadripartitionScore: Chao Zhang - Fix interface for computing support

v2.1.0 - 2026-02-02:
  * ChangeLog: Chao Zhang - Make helper function to constructor
  * StepwiseColorNNI: Chao Zhang - Initial code
  * AnnotatedBinaryTree: Chao Zhang - Bug fix in prune above and implementation of deep copy
  * StepwiseColorQuadripartitionScore: Chao Zhang - Initial code
  * StepwiseColorPlacement: Chao Zhang - Refactoring for conciseness
  * Color: Chao Zhang - Supporting quadripartiton
  * QUADRIPARTITION_STEPWISE_COLORABLE: Chao Zhang - Supporting quadripartiton

v2.0.1 - 2026-02-01:
  * ChangeLog: Chao Zhang - Save date of last update
  * InputParser: Chao Zhang - Display date of latest update
  * InputParser: Chao Zhang - Exit in name conflict and ensure shortcut format
  * AnnotatedBinaryTree: Chao Zhang - Add NNI and make left heavy
  * main: Chao Zhang - Change default -r -s --subsample-min
  * Driver: Chao Zhang - Change programName to caster




# FASTA header formats of bacterial long-read / hybrid assemblers

Reference for what `contigcheck.py` can read from a FASTA header alone.
Verified 2026-12-01 against official docs or the tools' own source code (default branch
at that date, not a pinned release; formats can change between versions).

**Evidence levels**
- `docs` – shown in the tool's official documentation
- `source` – read from the code that writes the header

## Summary

| Tool | Header format | Depth | Circular | Evidence |
|---|---|---|---|---|
| Unicycler | `>{n} length={len} depth={d:.2f}x[ circular=true]` | `depth=` normalised: divided by length-weighted median depth of the 10 longest contigs, so chromosome ≈ 1x | `circular=true` only for a single-segment component whose only link is to itself; **absent = not a completed circular replicon** | source [1], docs [1] |
| Autocycler | `>{n} length={len}[ depth={d:.1}\|unavailable][ circular=true topology=circular \| circular=false topology=linear]` | `depth=` only if `--reads` given to `combine`; a read-depth estimate (scaled winsorised mean of k-mer counts), not normalised | explicit `circular=true/false`; absent if not isolated | source [2], docs [3] |
| Trycycler | `>{cluster_dir}_consensus` e.g. `>cluster_001_consensus` | none | none | source [4] |
| Flye | `>contig_{n}` (multi-contig scaffolds: `>scaffold_{n}`) | none in FASTA; `assembly_info.txt` column 3 | none in FASTA; `assembly_info.txt` column 4 (Y/N) | source [5], docs [6] |
| Canu | `>tig%08u len={len} reads={n} class={contig\|bubble\|unassm} suggestRepeat=yes\|no suggestBubble=yes\|no suggestCircular=yes\|no trim={b}-{e}` | none (`reads=` is a read count) | `suggestCircular=yes` | source [7], docs [8]; `class` values are from docs, source parser uses `unassembled` |
| miniasm | `utg%.6d` + `l` or `c`, e.g. `utg000001c` | none | suffix `c` = circular unitig, `l` = linear | source [9] |
| hifiasm-meta | regex `^s[0-9]+\.[uc]tg[0-9]{6}[lc]`, e.g. `s1.ctg000001c` | none | suffix `c`/`l` – meaning **not stated** in docs | docs [10] |
| Plassembler (hybrid) | plasmids: `>{id} {token} plasmid_copy_number_short={x}x plasmid_copy_number_long={y}x[ circular=true]`, where `{token}` is the 2nd word of the input contig header passed through unchanged (format not documented); chromosome: `>chromosome` / `>chromosome_N`, no description | copy number, already relative to chromosome | `circular=true` (lowercase) | source [11] |
| Plassembler (`long` mode) | `>{id} len={len} plasmid_copy_number_long={y}x[ circular=True]` | as above | `circular=True` (capital T) | source [11] |
| Dragonflye | `>contig00001 len={len} origname={assembler name} polish={…} sw=dragonflye-{asm}/{ver} date={yyyymmdd}`; `contigs.reoriented.fa` adds ` rotated=True` | not in shown example | not in shown example | docs [12] |
| Shovill (short-read, for comparison) | `>contig00001 len={len} cov={cov} corr={n} origname=NODE_… date={yyyymmdd} sw=shovill/{ver}` | `cov=` | none | docs [13] |
| SPAdes / hybridSPAdes | `>NODE_{n}_length_{len}_cov_{kmer_cov}` (plasmidSPAdes adds `_component_X`; metaplasmid adds `_cutoff_N_type_circular`, circular only; metaviral can also add `_type_linear`/`_type_linearrepeat`) | `_cov_` = k-mer coverage of largest k (lower than read coverage) | none (GFA scaffold `TP:Z:circular`) | docs [14] |

## Corrections to the earlier draft
- **Canu**: docs template shows `covStat=` [8], but current source writes no `covStat` and does write `suggestBubble=` and `trim=` [7].
- **Autocycler**: writes `circular=false topology=linear` explicitly for linear isolated contigs; `depth=` is a read-depth estimate (not normalised) and only present with `--reads` [2][3].
- **Plassembler**: hybrid mode passes through the 2nd token of the input header (not necessarily a length) and writes `circular=true` lowercase; long mode uses `len=` and `circular=True` [11]. Chromosome contig has no depth field.
- **Dragonflye**: no `cov=`/`corr=`/`circular=` in the documented example (that was Shovill's format) [12][13].

## Implications for contigcheck
- Unicycler: missing `circular=true` can safely be read as "not circular" [1].
- Autocycler: `circular=false` is explicit; depth is not normalised, so it must be divided by a chromosome baseline.
- Plassembler: parse `plasmid_copy_number_long`/`_short` as **rel_depth directly** (chromosome = 1.0); not yet implemented.
- miniasm: name regex must include `utg` (currently only `ptg/atg/htg`).
- Canu, Flye, Trycycler, Dragonflye: no depth in FASTA → size + GC (+ circularity for Canu/miniasm).

## References
1. Unicycler source – `Segment.get_fasta_name_and_description_line()` in https://github.com/rrwick/Unicycler/blob/main/unicycler/assembly_graph_segment.py ; `AssemblyGraph.save_to_fasta()`, `completed_circular_replicons()`, `normalise_read_depths()` in https://github.com/rrwick/Unicycler/blob/main/unicycler/assembly_graph.py ; README "Chromosomes and plasmid depth": https://github.com/rrwick/Unicycler
2. Autocycler source – `write_unitig()` in https://github.com/rrwick/Autocycler/blob/main/src/combine.rs
3. Autocycler wiki, "Autocycler combine" (Read depth, Notes): https://github.com/rrwick/Autocycler/wiki/Autocycler-combine
4. Trycycler source – `consensus()` / `save_seqs_to_fasta()` in https://github.com/rrwick/Trycycler/blob/main/trycycler/consensus.py
5. Flye source – `ContigExtender::generateContigs` (`prefix = "contig_"`) in https://github.com/mikolmogorov/Flye/blob/flye/src/contigger/contig_extender.cpp ; `generate_scaffolds` (`"scaffold_"`) in https://github.com/mikolmogorov/Flye/blob/flye/flye/assembly/scaffolder.py
6. Flye docs, "Flye output" (assembly_info.txt columns): https://github.com/mikolmogorov/Flye/blob/flye/docs/USAGE.md
7. Canu source – `tgTig::dumpFASTA()` in https://github.com/marbl/canu/blob/master/src/stores/tgTig.C
8. Canu docs, Tutorial → Outputs → SEQUENCE: https://canu.readthedocs.io/en/latest/tutorial.html
9. miniasm source – `ma_ug_print()` (`"utg%.6d%c", ..., "lc"[p->circ]`) and `ma_ug_gen()` in https://github.com/lh3/miniasm/blob/master/asm.c
10. hifiasm-meta README, Output files: https://github.com/xfengnefx/hifiasm-meta
11. Plassembler source – `Plass.finalise_contigs()`, `Plass.finalise_contigs_long()`, `identify_chromosome_process_*()` in https://github.com/gbouras13/plassembler/blob/main/src/plassembler/utils/plass_class.py
12. Dragonflye README, Quick Start (`head -n4 dragonfly/contigs.fa`): https://github.com/rpetit3/dragonflye
13. Shovill README, Quick Start and Output files → contigs.fa: https://github.com/tseemann/shovill
14. SPAdes docs, "Contigs and scaffolds format": https://ablab.github.io/spades/output.html

## Verification log
2026-12-01: every claim re-checked by independent subagents against the sources above
(verbatim quotes required). All confirmed after these fixes: Unicycler depth/circularity
definitions added; Autocycler depth wording; Plassembler hybrid 2nd field; SPAdes
metaplasmid/metaviral suffixes; Canu `class` source/docs mismatch noted.

## Seen in the wild

<!-- paste real headers here with tool + version, e.g.
Unicycler 0.5.1: >1 length=5131221 depth=1.00x circular=true
-->

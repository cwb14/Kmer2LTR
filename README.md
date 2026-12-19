# Kmer2LTR

Find the two LTRs in an LTR retrotransposon (LTR-RT), measure how far they have
diverged, and date the insertion.

Give it a FASTA of putative intact elements, from any species and any annotation
tool. For each element it reports:

- **where each LTR starts and ends**
- **the divergence between the two LTRs** (Kimura 2-parameter, K2P). They are
  identical at insertion, so their divergence is a clock for the insertion
- **how much flanking genome your annotation wrongly included**, if any

It can also group elements into families, trim the extra flanks and plot the
divergence. It needs no training, no repeat library and no reference genome.

> This is a rewrite, and the current version. The original k-mer/MAFFT
> implementation is preserved unchanged on the
> [`legacy`](https://github.com/cwb14/Kmer2LTR/tree/legacy) branch.

## Install

```bash
git clone https://github.com/cwb14/Kmer2LTR.git
cd Kmer2LTR
mamba env create -f environment.yml
mamba activate kmer2ltr
pip install -e .
```

## Run

```bash
Kmer2LTR elements.fa.gz -o elements.tsv -t 20             # boundaries and divergence
Kmer2LTR elements.fa.gz -o elements.tsv -t 20 -u 7e-9     # and insertion age in years
```

`-u` is your species' substitution rate per site per year (`7e-9` is the usual
choice for *Arabidopsis thaliana*). It has no default, because a wrong rate
silently rescales every age.

| option | what it does |
|---|---|
| `-o` | output table (default: print to screen) |
| `-t` | number of processes (default: 1) |
| `-u` | substitution rate; fills `k2p_time` |
| `--trim-flanks` | write your elements with the extra flanking sequence cut off |
| `--ltr-cluster` | group elements into families by their LTRs (needs mmseqs2) |
| `--internal-cluster` | group them by the region between the LTRs, as a cross-check |
| `--perfect-ltr-rt` | write each element as it looked at insertion, with identical LTRs |
| `--plot` | draw the K2P density as a PDF, with an axis in years if `-u` is given |
| `--genome` | the genome the elements came from; adds strand and target-site duplications |
| `--resume` | continue an interrupted run (main table only, not the extra files) |

Less common options are in [docs/usage.md](docs/usage.md#advanced-flags).

## Output

One row per input element, in input order. Nothing is dropped, so filter on
`status` for clean intact elements:

```bash
awk -F'\t' 'NR==1 || $3=="pass"' elements.tsv > intact.tsv
```

Three *Arabidopsis* elements, main columns only (`cut -f1,4-7,10,11,19,25`), names
shortened:

| seq_id | ltr5_start | ltr5_end | ltr3_start | ltr3_end | flank5_len | flank3_len | k2p | k2p_time |
|---|---|---|---|---|---|---|---|---|
| NC_003070.9:3780765-3785720 | 1 | 440 | 4517 | 4956 | 0 | 0 | 0 | 0 |
| NC_003070.9:7714699-7722561 | 1 | 448 | 7402 | 7850 | 0 | 13 | 0.0113 | 803,673 |
| NC_003070.9:16012583-16019692 | 1 | 569 | 6544 | 7110 | 0 | 0 | 0.0233 | 1,663,738 |

The first inserted very recently. The second carries 13 bp of extra sequence
after its 3' LTR. The third inserted about 1.7 million years ago.

| column | number | meaning |
|---|---|---|
| `seq_id`, `seq_len` | 1–2 | element and its length |
| `status` | 3 | see below |
| `ltr5_start` … `ltr3_end` | 4–7 | LTR coordinates in the input sequence, 1-based inclusive |
| `ltr5_len`, `ltr3_len` | 8–9 | LTR lengths |
| `flank5_len`, `flank3_len` | 10–11 | extra sequence outside the element; 0 is perfectly bounded |
| `aln_len` … `n_gapcols` | 12–16 | LTR alignment: length, sites compared, transitions, transversions, gap columns |
| `identity`, `p_dist` | 17–18 | fraction of compared sites that match, and that differ |
| `k2p`, `k2p_se` | 19–20 | K2P divergence and its standard error |
| `bitscore` | 21 | strength of the LTR match |
| `flank_margin_bits` | 22 | confidence in the boundaries; near 0 is a close call |
| `cigar` | 23 | alignment of the two LTRs |
| `motif` | 24 | first and last two bases, usually `tg...ca`; reported, never used to find the ends |
| `k2p_time` | 25 | years since insertion; needs `-u` |
| `orientation`, `tsd`, `tsd_offset`, `tsd_input` | 26–29 | strand and target-site duplications; need `--genome` |

| `status` | meaning |
|---|---|
| `pass` | a significant LTR pair |
| `weak_pair` | a pair was found and measured, but is not significant |
| `k2p_undefined` | a pair was found, but is too diverged for K2P |
| `no_pair` | no LTR pair found |
| `too_short` | under 100 bp |
| `all_ambiguous` | all `N` |

### Families

`--ltr-cluster` writes one table per identity, from 0.70 to 0.98 (column 1 the
family, column 2 the member). **Start with 0.75.** Lower identities give broader
families, higher ones split them toward recent bursts.

## How well it works

**Boundaries.** Kmer2LTR never uses target-site duplications to place a boundary,
so they are an independent check. At the elements it calls perfectly bounded,
they are 8 to 12 times more common than at shifted control positions, in
*Arabidopsis*, *Poa* and human.

**False positives.** None of 31,315 shuffled sequences passed, and 5% of 46,823
real transposons that are not LTR-RTs did.

**Families.** Agreement with curated family names at 0.75 (1 is perfect) is 0.88 in
*Arabidopsis*, 0.91 in rice and 0.94 in maize.

**Speed.** 256,776 elements took 7 minutes on 20 cores. Elements are read one at a
time, so large files are fine.

The full benchmarks are in [docs/benchmarks.md](docs/benchmarks.md).

## Where it can go wrong

- **It finds LTR pairs, not LTR-RTs.** Any sequence whose two ends match can pass,
  so give it elements that were already called as LTR-RTs.
- **Very short flanks are often missed.** By default it finds 30% of 5 bp flanks,
  with false flanks on 0.6% of clean elements. If your sequences are padded with
  genome, try `--flank-sensitivity balanced` (56%, but 7.8% false).
- **LTRs that carry a tandem repeat** can be called too far in, which shows up as
  flanks on elements that should have none. Try `--period-rule outermost`.
- **At family identities of 0.80 and above**, some large maize families split.
- **Elements stored reverse-complemented** need `--genome` for `--trim-flanks` to
  correct the coordinates in their names.

## More

- [docs/usage.md](docs/usage.md): every option and column in detail, and how it works
- [docs/benchmarks.md](docs/benchmarks.md): what was measured, on what data
- [docs/design.md](docs/design.md): the reasoning behind each step

Run the tests with `pytest`.

## Citation

Kmer2LTR was published with PrinTE. If you use it, please cite the paper and say
which version you used (this is 1.1.0; the paper used 1.0.0):

> Benson CW, Chen TH, Thomson SJ, Deng CH, Ou S. PrinTE: a forward simulation
> framework for studying the role of transposable elements in genome expansion and
> contraction. *Nature Communications* 17, 11126 (2026).
> https://doi.org/10.1038/s41467-026-78884-0

## License

GNU General Public License v3. See `LICENSE`.

Copyright (c) 2026 Chris Benson.

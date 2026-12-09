# fastan2trash

Run [FasTAN](https://github.com/thegenemyers/FASTAN) on a genome and get its tandem repeats as a monomer table in the
shape [TRASH](https://github.com/vlothec/TRASH) / trash-py writes (`*_repeats_with_seq.csv`): one row per repeat unit,
with its coordinates and sequence.

FasTAN's parse gives the cut points between units, so each monomer has its real length, indels included, rather
than a fixed period.

## Install

Build FasTAN and FASTGA (for `FAtoGDB` and `ONEview`) and put them on your PATH:

```
git clone https://github.com/thegenemyers/FASTAN && make -C FASTAN
git clone https://github.com/thegenemyers/FASTGA && make -C FASTGA
export PATH=$PWD/FASTAN:$PWD/FASTGA:$PATH
git clone https://github.com/mbeavitt/fastan2trash
```

The converter needs only Python 3.9+ (standard library).

## Run

```
fastan2trash/fastan2trash -t 16 -o out genome.fa.gz
```

This writes `out/genome_repeats_with_seq.csv`, plus FasTAN's own `out/genome.1ano` and log.

Options:

- `-t N`: FasTAN threads (default 8)
- `-o DIR`: output folder (default .)
- `--adjacent-divergence`: also give each unit's edit distance to the next unit, as a percentage (slower)
- `--keep-overlaps`: keep overlapping calls that share a period (by default the set covering the most bp is kept)

If you already have a `.1ano` from `FasTAN -mp`, convert it directly:

```
python3 fastan_to_trash.py genome.1ano genome.fa.gz genome_repeats_with_seq.csv
```

## Output columns

| column | meaning |
|---|---|
| seqID | FASTA header, first word |
| arrayID | FasTAN call number |
| start, end | unit position, 1-based inclusive |
| strand | always `+` (FasTAN does not report strand) |
| score | 100 minus FasTAN's array divergence |
| eval, score_template | -1 (no TRASH equivalent) |
| width | unit length |
| class | `<period>_<rank>`, periods ranked by the bp they cover (`178_1` = the most abundant 178 bp family) |
| sequence | unit sequence, lower case |
| array_divergence_pct | FasTAN's divergence for the whole call |
| adjacent_divergence_pct | with `--adjacent-divergence` |
| boundary_method | `fastan_P` (cut from FasTAN's parse) |

## Things to know

- Only whole units are written: the partial units at each end of a call are left out.
- FasTAN does not parse every call (it skips some near-tandem ones). Those are counted and skipped.
- FasTAN reports one period per call. Where a higher-order repeat is very regular it may call the HOR period instead
  of the monomer, and you get HOR-length units.
- FasTAN has no unit size limits. To compare with TRASH (`-i 7 -m 1000` by default), filter `width` to the same range.
- Read the `.1ano` with `ONEview`, as here, rather than FASTGA's `ANOtoBED`: in current builds `ANOtoBED` gives
  coordinates relative to contigs, not scaffolds, and can attach the wrong parse to a call.

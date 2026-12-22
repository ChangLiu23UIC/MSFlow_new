---
name: upset-plot
description: >
  UpSet plot of the overlap of two or more sets of proteins (or peptides, sites, genes), with the
  intersection table and a membership table; optionally an area-proportional (Euler-style) Venn
  diagram of two or three sets instead. Use for the overlap of identified proteins between
  samples, groups, software tools or replicates, or of significant protein lists across
  comparisons or time points, above all when there are four or more sets. The sets are several
  identifier list files, or the columns of one intensity matrix (a protein is in a sample when
  it has a value, in a group when it has a value in at least N replicates).
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "intersections.csv"
  - "membership.csv"
  - "upset_plot.png"
  - "venn_diagram.png"
parameters:
  - name: inputs
    type: string
    description: Two or more identifier list files (one set each), or one matrix whose sample columns are the sets; space- or comma-separated
    required: true
  - name: output_dir
    type: string
    description: Folder for the plot and the tables
    required: true
  - name: kind
    type: enum
    values: ["upset", "venn"]
    description: UpSet plot (any number of sets), or an area-proportional Venn diagram (two or three sets only)
    default: "upset"
  - name: labels
    type: string
    description: Names of the sets, comma-separated, in the order of the list files; default is the file names
  - name: list_column
    type: string
    description: Column holding the identifiers, in list files that are tables or in the matrix; default is the first of id_columns present, else the first column
  - name: id_columns
    type: string
    description: Identifier columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: columns
    type: string
    description: Sample columns of the matrix to use as sets, comma-separated; default is every numeric column
  - name: group_dict
    type: string
    description: 'Groups of sample columns of the matrix as JSON, e.g. {"control": ["s1","s2"], "treated": ["s3","s4"]}; the sets are then the groups'
  - name: min_valid
    type: integer
    description: With group_dict, the number of replicates of a group a protein must have a value in to belong to the group
    default: "1"
  - name: zero_is_valid
    type: boolean
    description: Count a zero in the matrix as a value (by default zero and empty both mean not found)
    default: "false"
  - name: sort_by
    type: enum
    values: ["size", "degree"]
    description: Order of the bars, largest intersection first, or by number of sets (single sets, pairs, ...)
    default: "size"
  - name: min_size
    type: integer
    description: Intersections with fewer identifiers than this are not drawn (they stay in the table)
    default: "1"
  - name: max_intersections
    type: integer
    description: Draw at most this many bars
    default: "30"
  - name: title
    type: string
    description: Plot title
---

# UpSet plot; overlap of lists

Works out which identifiers are shared by which sets and draws it as an UpSet plot (Lex et al.
2014): a bar per intersection, a dot matrix below saying which sets the bar stands for, and the
set sizes at the left. Each bar is an exclusive intersection: the identifiers in exactly the
sets with a filled dot and in no other set, so the bars add up to the number of different
identifiers.

```bash
python scripts/upset_plot.py --inputs maxquant.txt fragpipe.txt diann.txt spectronaut.txt \
  --labels MaxQuant,FragPipe,DIA-NN,Spectronaut --output_dir out

python scripts/upset_plot.py --inputs protein_matrix.csv --min_valid 2 \
  --group_dict '{"control": ["c1","c2","c3"], "treated": ["t1","t2","t3"]}' --kind venn --output_dir out
```

## Where the sets come from

- Two or more files: each is one set. A `.txt` or `.tsv` file without tabs is read as one
  identifier per line (blank lines and lines starting with `#` are ignored; a first line equal
  to `list_column` or to one of `id_columns` is taken as a header). A `.csv`, `.xlsx`, or
  tab-separated file is a table, and the identifiers are its `list_column`. Every row of such a
  table is in the set: to keep only the significant proteins of a results table, run
  `filter-table` first.
- One file: a matrix with an identifier column and one column per sample. A protein is in a
  sample when its value is a number other than zero (`zero_is_valid` keeps zeros). With
  `group_dict` the sets are the groups, and a protein is in a group when it is valid in
  `min_valid` or more of the group's samples. A 0/1 membership matrix works the same way.

## Options

- `kind venn`: circles whose areas and overlaps follow the counts, drawn with `matplotlib_venn`.
  With three sets the areas are only approximately proportional (three circles cannot always
  match seven counts). Two or three sets only; an empty set is an error.
- `sort_by`, `min_size`, `max_intersections` only change which bars are drawn and in what order.

## What it writes

- `upset_plot.png`, or `venn_diagram.png` with `kind venn` (200 dpi).
- `intersections.csv`: one row per non-empty exclusive intersection: `intersection` (the set
  names joined by " & "), a 0/1 column per set, `degree` (number of sets), `size`.
- `membership.csv`: one row per identifier: `identifier`, a 0/1 column per set, `n_sets`,
  `intersection`. Filter it on `intersection` to get the proteins of one bar.

## What it does not do

- No test of whether an overlap is larger than chance (hypergeometric or Fisher test).
- The plain equal-circle Venn of two or three list files is `venn-diagram`; deriving shared and
  unique protein lists from a matrix with a Venn is `shared-unique-proteins`.
- No Venn for four or more sets, and no exact Euler diagram with ellipses.
- Identifiers are compared as written: `P12345` and `P12345-2`, or `P1;P2` and `P1`, are
  different.

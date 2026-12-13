#import "@preview/typart:0.3.0" as ta

#set page(width: auto, height: auto, margin: 1.5em)
#set text(size: 8.5pt)

#let c-input = ta.palette.at(4)   
#let c-dec   = ta.palette.at(2) 
#let c-orf   = ta.palette.at(1)   
#let c-non   = ta.palette.at(0)

#align(center + bottom)[
= Flowchart of ORF and NON-ORF Catalog Creation 
]


#ta.flowchart(
  dir: ttb,
  gap: (2.8em, 2.1em),
  inset: 0.65em,
  group-inset: 1em,
  avoid-crossings: true,
  title-style: (weight: "bold", size: 9pt),
  caption-style: (size: 7.5pt),

  // Inputs & Sample Resolution ---
  ta.node(
    "meta_in", (0, 0),
    [*Metadata* \ `database/runs_metadata.tsv`],
    shape: "pill",
    fill: c-input,
  ),
  ta.node(
    "bakta_in", (2, 0),
    [*Bakta Annotations* \ `jsons/<ID>.json(.xz)` ],
    shape: "pill",
    fill: c-input,
  ),
  ta.node(
    "resolve", (1, 1),
    [*Resolve & Parse Sample JSON* \ Match `genome_id` / `sra_ids` (`find_json_file`) \ Iterate over `features[]`],
    fill: c-input.lighten(35%),
    width: 19em,
  ),
  ta.node(
    "is_cds", (1, 2),
    [`feat.type == "cds"`?],
    shape: "diamond",
    fill: c-dec,
  ),

  // Parallel ORF & Non-ORF Branches ---
  ta.group(
    [ORF Branch (CDS · Amino Acids)],
    name: "orf_grp",
    fill: c-orf.lighten(82%),
    ta.node(
      "orf_extract", (0, 3),
      [*Extract `aa` Sequence* \ Skip empty sequences \ Optional `--filter-orfs`: drop \ `"hypothetical protein"` & len $in.not$ `[40, 2000]`],
      fill: c-orf,
      width: 18.5em,
    ),
    ta.node(
      "orf_count", (0, 4),
      [*Count & Deduplicate ORFs* \ `Counter(orf_seqs)` $->$ per-sample `count` \ Collect `{gene, product, ids}` per unique `aa`],
      fill: c-orf,
      width: 18.5em,
    ),
    ta.node(
      "orf_tables", (0, 5),
      [*Per-Sample ORF Tables* \ `database/complete_tables/<ID>.tsv` \ `[locus, type, product, sequence, count]` \ `database/orfs/<ID>.tsv` (`[orf, templates]`)],
      fill: c-orf.lighten(30%),
      width: 18.5em,
    ),
  ),

  ta.group(
    [Non-ORF Branch (Non-CDS · Nucleotides)],
    name: "non_grp",
    fill: c-non.lighten(82%),
    ta.node(
      "non_extract", (2, 3),
      [*Extract `nt` Sequence* \ tRNA, rRNA, ncRNA, sRNA, CRISPR, reg. \ Skip empty sequences \ (omitted if `--skip-non-orfs`)],
      fill: c-non,
      width: 18.5em,
    ),
    ta.node(
      "non_count", (2, 4),
      [*Count & Deduplicate Non-ORFs* \ `Counter(non_orf_seqs)` $->$ per-sample `count` \ Collect `{type, gene, product, ids}` per `nt`],
      fill: c-non,
      width: 18.5em,
    ),
    ta.node(
      "non_tables", (2, 5),
      [*Per-Sample Non-ORF Tables* \ `database/complete_tables_non_orfs/<ID>.tsv` \ `[locus, type, product, sequence, count]` \ `database/non_orfs/<ID>.tsv` (`[non_orf, templates]`)],
      fill: c-non.lighten(30%),
      width: 18.5em,
    ),
  ),

  ta.node(
    "label_norm", (1, 5),
    [*Record Sample Metadata* \ Stem: `genome_id` (or `sra_ids[0]` \ with `--use-sra-id`) $->$ `<ID>.tsv` \ Normalize label: `R` / `S`],
    fill: c-input.lighten(35%),
    width: 15.5em,
  ),

  ta.group(
    [Outputs (After All Samples)],
    name: "global_grp",
    ta.node(
      "all_orfs", (0, 6),
      [*ORF Catalog* \ `database/all_ORFs.json.xz` \ `aa` $->$ `{gene, product, ids}`],
      shape: "pill",
      fill: c-orf,
      width: 18.5em,
    ),
    ta.node(
      "meta_out", (1, 6),
      [*DeepMDC Metadata* \ `database/metadata.tsv` \ `database/metadata_non_orfs.tsv` \ (`[ID, CIP, Real_CIP]`)],
      shape: "pill",
      fill: c-input,
      width: 15.5em,
    ),
    ta.node(
      "all_non_orfs", (2, 6),
      [*Non-ORF Catalog* \ `database/all_non_orfs.json.xz` \ `nt` $->$ `{type, gene, product, ids}`],
      shape: "pill",
      fill: c-non,
      width: 18.5em,
    ),
  ),

  // --- Edges ---
  ta.edge("meta_in", "resolve"),
  ta.edge("bakta_in", "resolve"),
  ta.edge("resolve", "is_cds"),

  ta.edge("is_cds", "orf_extract", label: [*YES*]),
  ta.edge("is_cds", "non_extract", label: [*NO*]),

  ta.edge("orf_extract", "orf_count", "orf_tables"),
  ta.edge("non_extract", "non_count", "non_tables"),

  ta.edge("orf_count", "all_orfs", exit: left, enter: left, label: [merge `aa`], label-pos: 50%),
  ta.edge("non_count", "all_non_orfs", exit: right, enter: right, label: [merge `nt`], label-pos: 50%),

  ta.edge("orf_tables", "label_norm", dash: "dashed"),
  ta.edge("non_tables", "label_norm", dash: "dashed"),
  ta.edge("label_norm", "meta_out"),
)

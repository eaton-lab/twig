# Trace a candidate gene's genomic neighborhood

A discordant gene tree can suggest horizontal transfer or retention of an older duplicate. Use `twig hgt-evidence` to ask where the candidate copy occurs and what occupies the corresponding interval in relatives. The command can run before reconciliation. Its evidence tables can also be interpreted alongside AleRax events from a later analysis.

```bash
twig hgt-evidence --samples samples.tsv --anchors anchors.tsv \
    --parent-maps prepared/isoform-parents --walk-genes 15 --workers 2 --threads 2 \
    -o neighborhood-review
```

Use the same sample labels and releases as in `twig graft`. The sample manifest supplies the protein FASTA, genomic GFF and genome FASTA using the `pep`, `gff` (or `annotation`) and `genome` columns. Paths may be absolute or relative to the manifest. Each reviewed parent map links the FASTA protein to its source gene and contig. Transcriptome-only samples and incomplete bundles are recorded as unassessed.

Supply a tab-separated anchor table. In the source assembly, the focal gene must lie wholly between the two specified genes in increasing genomic coordinates. Use exact IDs from the source PEP file. Each row defines one comparison.

```text
neighborhood	assembly	left	focal	right
candidate_inner	Species_A	protein_41	protein_42	protein_43
candidate_wider	Species_A	protein_40	protein_42	protein_48
second_copy	Species_A	protein_96	protein_97	protein_98
```

Start with immediate neighbors and a known comparison locus. If a neighboring gene belongs to a repeated family or has moved, use `--walk-genes 15` to test the nearest left gene against successively more distant right genes, and pairs at equal offsets on both sides. The walk uses annotated gene order and picks the longest mapped PEP per additional anchor, with ties broken by protein ID. The original anchor pair is always tested. Supply extra explicit pairs to explore other combinations. Report the span and intervening genes for each usable pair. Overlapping brackets from the same genome measure sensitivity to the anchor choice and share much of their evidence.

## Reading the outputs

- **`intervals.tsv`** gives the anchor decision and focal search result for every sample and comparison. Coordinates use one-based inclusive positions and exclude both flanking genes. Orientation describes the interval relative to the source genome. A zero-base interval between adjacent anchors has an end one base before its start.
- **`genes.tsv`** lists annotated gene and pseudogene features overlapping each interval, including features that cross a boundary. An empty inventory means that this GFF supplies no intervening gene features.
- **`tested-anchors.tsv`** identifies the proteins used in every bracket. With `--walk-genes`, `flank-walk.tsv` records each source position and any reason it was unavailable.
- **`genomic-hits.tsv`** gives miniprot hit coordinates on the assembly, protein coverage and identity as fractions, and its frameshift and internal-stop counts. A genomic hit without a matching annotated protein merits locus review. Even a full-length hit needs transcript or other evidence before changing a gene model.
- Sample directories retain the unfiltered DIAMOND output, qualifying protein hits and competitors, extracted genomic windows, miniprot GFF/PAF, commands and tool logs. `queries.tsv` maps search labels to source protein IDs. `run.json` records the settings, tool versions and output SHA-256 checksums after successful completion.

DIAMOND searches each whole target proteome. The default anchor thresholds are 40% identity and 65% coverage of **both** proteins. Distinct protein isoforms linked to one genomic gene count as one anchor locus. Twig considers loci within 90% of the best qualifying bit score for each flank and requires a unique pair on one contig, with compatible strand orientation and spacing up to 1 Mb. Either orientation of a conserved block is allowed. This is a forward protein search with a positional check. For pivotal intervals, separately verify reciprocal matches against the source proteome.

Twig searches the bracketed DNA with the focal protein even when the target annotation has no homolog there. A negative result applies to the tested interval at miniprot's sensitivity. The table distinguishes an assembled interval with no detectable hit, an incomplete interval with ambiguous bases, and failure to locate two flanks. Short, divergent remnants can escape miniprot. A local six-frame translated search can test that possibility. Assigning a transfer, its donor or its direction also requires phylogenetic evidence.

## Compare a block and its neighboring gene trees

Choose a bracket marked `resolved` in at least two genomes in `intervals.tsv`. Supply the same assembly releases for those samples. Add other proteomes to the sample manifest to give each tree a wider comparison, including relatives of both the candidate recipient and the proposed donor. Each proteome needs its corresponding parent map.

```bash
twig hgt-evidence --compare-block neighborhood-review \
    --neighborhood candidate_inner.L01_R06 \
    --samples samples.tsv --parent-maps prepared/isoform-parents \
    --affinity-assembly Species_D --workers 4 --threads 2 -o block-review
```

Open **`block-review/index.html`** locally. The first panel shows the bracket on each assembly. The ribbons connect DNA matches between the same flanking anchors. Each row under “Neighbor gene trees” follows one annotated gene, including the two flanking anchors as controls. Choose **Labeled tree** to see the unrooted tree with sample, gene, branch lengths and FastTree local SH-like support. The queried protein is marked at its tip. Colors identify the affinity sample and the other interval proteins. The tip table gives the original protein identifiers. A query with insufficient homologs retains its table and finding.

| Question | File | What to inspect |
|---|---|---|
| Where does shared DNA stop and resume? | `boundaries.tsv` | For a `bracketed_gap`, the two facing aligned bases on each genome enclose the intervening sequence. Subtract the endpoints and exclude both aligned bases to obtain the gap size. Coordinates follow the source anchor order and can decrease on the target. |
| Are there competing matches or smaller gaps? | `dna-segments.tsv`, `chain-gaps.tsv`, `dna/*/blastn.tsv` | The raw BLASTN traceback and the retained, inverted, competing and off-chain segments explain the reported boundary. A gap in the ordered chain can still contain repetitive, divergent or rearranged homologous DNA. |
| Does another interval gene group with the proposed donor? | `neighbor-trees.tsv` | Follow each gene's sample, homolog count, sampled samples, affinity-assembly tips, tested split and local SH-like support. `other_tips_in_split` identifies a broader grouping. A missing qualifying homolog or insufficient sampling leaves that comparison unresolved. |
| Which isoforms and paralogs were compared? | `trees/q*/tips.tsv`, `homologs.fa`, `aligned.fa`, `tree.nwk` | Each bait is the longest linked protein of that local gene. When a gene has enough sampled homologs, its directory contains the alignment and tree. `capped_samples` identifies samples where additional homologous loci qualified. Unfiltered DIAMOND hits remain under `search/`. |
| How do I reproduce it? | `run.json`, `search-inputs.tsv`, per-tool `commands.jsonl` and `tools.log` | The receipt records checksums, thresholds, versions and the prior neighborhood receipt. The search inventory records the proteome and parent-map checksums. |

Twig includes both anchor genes in each DNA window and checks the intervening sequence against the earlier receipt. BLASTN searches both strands. The comparison splits the traceback at indels of at least 40 bases and considers segments of at least 100 alignment columns and 70% identity. It retains an ordered chain maximizing the number of matching bases after marking competing placements. The covered span measures how much of a feature lies within these segments, including mismatches and short indels. A bracket describes the interval of divergence at these settings. Locating an insertion or deletion to a single base requires more evidence.

For each protein, the default DIAMOND thresholds require 40% identity and 65% coverage of both proteins. Twig retains up to `--copies-per-assembly` loci per sample (default 3), plus qualifying block baits. MAFFT aligns the sampled proteins and FastTree estimates an LG tree with local SH-like supports. Twig checks both sides of every internal edge for a group containing the bait and at least one affinity-assembly tip, allowing other block copies in the same group. Local support of at least 0.95 flags an exclusive split for review. A family with restricted sample sampling, a partial model, or many capped paralogs warrants individual review before inferring shared transfer. The DNA comparison requires BLASTN, and the tree screen uses DIAMOND, MAFFT and FastTree from the user's PATH. AleRax reconciliation remains optional.

## Validate selected splits with IQ-TREE

The standard report draws every inferred FastTree with ToyTree. IQ-TREE is optional. Use the query IDs in the report to test particular splits on the **same protein alignments and complete tip sets**. For example:

```bash
twig hgt-evidence --export-report block-review --validate-iqtree q04 q07 \
    --iqtree-threads 2 -o checked-neighbors.zip
```

The same options work with `--compare-block`. Fresh tests run sequentially under LG+G4 with 1,000 SH-aLRT replicates, 1,000 ultrafast bootstrap replicates, and seed 12345. Use `--iqtree /path/to/iqtree2` if the executable is outside PATH. Only queries with a saved FastTree split can be tested. The report checks both sides of each unrooted edge for that exact bipartition. It distinguishes a recovered split, an absent split and unavailable edge support. The shared-site count is the number of alignment columns with a standard amino acid in every member of the tested side.

Each validated query has a second labeled tree with SH-aLRT/UFBoot percentages. `iqtree-validation/split-comparison.tsv` records the split, comparable sites and both support values; `verification.json` identifies the software, settings, alignment and treefile hashes. Results already saved within a completed block are included on ordinary export. To use validations from a separate directory or an extracted Twig supplement:

```bash
twig hgt-evidence --export-report block-review \
    --iqtree-results previous-report/iqtree-validation -o reviewed-neighbors.zip
```

Twig verifies the saved alignment and tree checksums, checks tip identities and calculates the split comparison again. Reuse needs no IQ-TREE installation. A successful validation establishes agreement between two tree methods on these sequences. Inferring a transfer and its direction requires additional evidence.

## Share a completed block comparison

```bash
twig hgt-evidence --export-report block-review -o neighborhood-supplement.zip
```

Give collaborators the ZIP. After extracting it they can open `index.html` offline, follow each boundary to its coordinate table, and open each gene's sampled alignment, tip map and unrooted Newick. The headline counts individual queries, including flanking controls. Two queries in different samples can represent the same neighboring locus. For a static reading copy, choose **Print / Save PDF** in the HTML. The ZIP is the more useful supplement for anyone checking an individual copy or reusing the numerical results.

Export reads the completed block receipt and checks the SHA-256 of each source evidence file used. Ordinary export and validation replay work without the original genomes or search tools. `provenance.json` identifies the source and upstream receipts, input manifest digest, tool versions and analysis settings. `SHA256SUMS` covers the files in the ZIP. Verify the extracted directory with `sha256sum -c SHA256SUMS`. Use a new output filename for each edition.

The archive contains the **sampled aligned amino acid sequences**, sample and gene identifiers, genomic coordinates and input digests. Review these for publication permissions. Full assemblies, working-directory paths and diagnostic logs stay in the analysis directory. The ZIP includes the labeled drawings and any requested independent split checks. A manuscript figure or additional study-specific analyses can accompany it.

## Follow a running analysis

New runs print phase names, elapsed seconds and counts to standard error and save the same events in `progress.jsonl`. For example, use `tail -f block-review/progress.jsonl` during a comparison. During parallel work, each finished sample or query has a timestamp and a completed/total count. The terminal shows periodic milestones. Results retain their original sample and query order. A failure records the phase and error. Per-tool command arguments and output remain available in the corresponding sample, DNA comparison or query directory. The final result path is printed on standard output. Older runs with a completed block receipt can be exported directly.

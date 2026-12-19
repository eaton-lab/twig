# twig root-gtrees

Root each full-family gene tree by reconciling its copies against a rooted species tree. This is useful when a family lacks the study outgroup, or when the outgroup itself has multiple copies. Twig uses the sample recorded for each retained copy in the inference ledger. It preserves the gene-tree topology and branch-support labels while evaluating alternative root positions.

## Worked example — 199 public plant gene trees

Start in the project directory from [tree inference](infer-gtrees.md). The review handed off 199 families and held OG0011855. Use the [50-sample ASTRAL-Pro estimate rooted on *Amborella trichopoda*](infer-sptree.md#root-and-inspect-the-species-tree). The downloadable [species-rooted.nwk](examples/public-200/species-rooted.nwk) is the exact reference used here.

```bash
twig root-gtrees \
  -i gene-trees-profile-05/ \
  -s species-rooted.nwk \
  -o gene-roots/ \
  > gene-roots.log 2>&1
```

Twig checks the gene-tree checksums and copy assignments in the input project. For each tree, it asks ToyTree to place the root on every candidate edge and score the resulting reconciliation. With the default weights, each duplication costs 3, each loss costs 1 and extra lineages have zero weight. These are counts implied by the gene and species topologies. They are conditional on the supplied species tree, which in this example was itself estimated from these families.

### Results

```text
[tree-root] Checking 200 families against 50 species tips; weights=(3, 1, 0).
[tree-root] Verified 50 rooted families.
[tree-root] Verified 100 rooted families.
[tree-root] Verified 150 rooted families.
[tree-root] 199 rooted, 1 held; 16 families have tied roots. See run.json.
```

The run scored **15,001 candidate root edges** across 199 gene trees and 7,799 copies. **183 families** had a unique minimum and **16** had between 3 and 25 equally scoring roots. OG0011855 remained held. A post-run audit verified each displayed root against its scored split, the full set of input splits and support labels against each rooted Newick, and all per-copy decisions against the inference ledger. [Download the 200-family audit](examples/public-200/tree-root-audit.tsv).

## Read a unique minimum — OG0010936

This family has 49 retained copies from 39 samples and lacks an *Amborella* tip. Twig scored all 95 edges. Only the terminal edge leading to the *Aquilegia* copy `Aqcoe2G064200.1.p` reached the minimum. Its inferred 18 duplications and 42 losses give a cost of **96**. The reconciliation also counted 23 extra lineages. The next distinct cost is **97**. A unique winner with a one-unit gap is worth checking for sensitivity to the weights or the supplied species topology.

<iframe src="../examples/public-200/OG0010936.rooted.html" title="OG0010936 gene tree rooted on the Aquilegia copy" style="width:100%; height:650px; border:1px solid #dde4e6;"></iframe>

[Full-size drawing](examples/public-200/OG0010936.rooted.html) · [Rooted Newick](examples/public-200/OG0010936.rooted.nwk) · [Input Newick](examples/public-200/OG0010936.nwk)

Read the tree from left to right. Tip labels retain the sample and original copy identifier as encoded by Twig. Internal branch labels are the original IQ-TREE SH-aLRT/UFBoot percentages. They measure support for an unrooted split. Root placement is assessed separately by comparing reconciliation costs. Both drawings use cladogram spacing for readability.

## Recognize an ambiguous root — OG0011037

This family has 50 copies and 97 possible root edges. Thirteen edges tie at cost **198**. The displayed tree roots on the terminal edge of *Cuscuta australis* RAL54505.1. The edges leading to the single *Cornus florida* and *Hydrangea quercifolia* tips are equally good under the same scoring rule. The next distinct cost is 203. That five-unit gap separates the set of 13 winners from the remaining edges; it gives no preference to *Cuscuta* among the winners. An inference that depends on *Cuscuta* branching first would need additional evidence.

<iframe src="../examples/public-200/OG0011037.rooted.html" title="OG0011037 gene tree showing one of thirteen equally scoring roots" style="width:100%; height:650px; border:1px solid #dde4e6;"></iframe>

[Full-size drawing](examples/public-200/OG0011037.rooted.html) · [Rooted Newick](examples/public-200/OG0011037.rooted.nwk) · [Scores for all 97 edges](examples/public-200/OG0011037.edges.json)

??? example "Draw a rooted family with the ToyTree CLI"

    Run from the project directory. Use the other family's rooted Newick to reproduce its figure. Reading internal labels as names preserves the paired IQ-TREE support strings.

    ```bash
    toytree draw \
      -i gene-roots/OG0010936/rooted.nwk \
      --internal-labels name \
      --ladderize \
      --width 1000 \
      --height 1250 \
      --use-edge-lengths false \
      --edge-labels name \
      --edge-labels-style font-size=9px fill='#4b6671' \
      --edge-style stroke='#426d72' \
      --tip-labels-style font-size=12px \
      -o OG0010936.rooted.html
    ```

## Inspect the evidence

| File under `gene-roots/` | What to look for |
|---|---|
| `run.json` | Check completion status, weights and input checksums. Under `families`, look for `root_optima` greater than one or a small `root_gap`. |
| `<family>/edges.json` | Each candidate root is identified by the tip IDs on one side of its split. Compare every row marked `optimal`. Exactly one row has `displayed: true`. |
| `<family>/unrooted.nwk` and `rooted.nwk` | The verified original gene tree and its displayed rooting. Twig reloads the written tree to verify its tips, unrooted splits, support strings and selected root. |
| `copies.tsv` | Carries forward the original copy decisions, with root evidence and checksums on copies in inferred trees. Held and excluded copies remain in the ledger. |
| `species.nwk` | Exact snapshot of the rooted species tree used for reconciliation. |

The gap is the cost difference to the best **strictly worse** edge. Several edges can tie at the minimum and still have a large gap. For ties, ToyTree uses root-to-tip distance variation to select a representative for display. Inspect competing roots before interpreting the direction of duplication or transfer. Transfer is outside this reconciliation model.

To test how the extra-lineage penalty affects placement, run the command again with `--weights 3 1 1` and a new output directory. Compare which splits are optimal within each family. A changed split indicates sensitivity to that modeling choice.

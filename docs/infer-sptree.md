# twig infer-sptree

Estimate a species tree from a completed [infer-gtrees project](infer-gtrees.md). Twig checks each family tree's SHA-256 and tip set, then uses the sample assigned to each retained copy in `copies.tsv`. One input gene tree represents one family. Missing samples are allowed. Bootstrap replicates do not enter as additional loci.

## Worked example — the 200 public plant families

Use the existing gene-tree output from the preceding tutorial. Put the native ASTER executables `astral4` and `astral-pro3` on PATH, or provide their paths with `--astral` and `--astral-pro`. The [ASTER installation guide](https://github.com/chaoszhang/ASTER) describes the executables.

```bash
twig infer-sptree \
  -i gene-trees-profile-05/ \
  --threads 4 \
  -o species-trees/
```

The default runs two fits sequentially. ASTRAL-IV takes families with exactly one retained tip per **represented** sample. ASTRAL-Pro takes all eligible families, including single-copy families. Both require at least four distinct samples. Raise this threshold with `--min-samples`. Use `--method astral` or `--method astral-pro` to request just one fit.

The tutorial ran on brain against the existing 199 gene trees. A local replay from the same ledgers produced an identical species Newick by SHA-256. The progress report included

```text
[species-tree] astral: skipped; no eligible families.
[species-tree] astral-pro: fitting 199/200 families across 50 samples.
```

| Outcome | Families | Interpretation |
| --- | ---: | --- |
| Held before gene-tree inference | 1 | The reviewer excluded OG0011855. |
| Strictly single-copy among represented samples | 0 | Every completed gene tree has more than one tip for at least one sample. |
| Included by ASTRAL-Pro | 199 | The estimate uses all 7,799 retained tips across 50 samples. |

OG0010936 has 49 tips from 39 samples. Its ledger row reads `multicopy` for ASTRAL and `included` for ASTRAL-Pro. Multiplicity is measured from the retained tips and does not establish that each extra copy is a distinct genomic locus. The example panel selected families for sample coverage. A strict single-copy estimate for this study would require extending the family set or justifying a separate ortholog selection. [Family decisions](examples/public-200/species-families.tsv) · [Unrooted species tree](examples/public-200/species-astral-pro.nwk)

## Root and inspect the species tree

All 50 samples in this example are flowering plants. We root the ASTRAL-Pro estimate on the terminal edge of *Amborella trichopoda*, the sampled representative of the sister lineage to the remaining living angiosperms. This biological rooting choice is independent of the broader “outgroups” category used to enforce family coverage in `twig graft`. [Amborella Genome Project (2013)](https://doi.org/10.1126/science.1241089)

<figure style="margin: 1rem 0;">
  <iframe src="../examples/public-200/species-rooted.html" title="ASTRAL-Pro species tree of 50 flowering plants rooted on Amborella trichopoda, with local branch support" style="display:block; width:100%; height:1240px; border:0; background:white;"></iframe>
  <figcaption>ASTRAL-Pro species tree from 199 families. Read from the root on the left toward the tips. Internal edges are labeled with ASTRAL-Pro local support on a 0–1 scale, rounded to two decimals. The drawing uses cladogram spacing. The rooted Newick retains branch lengths.</figcaption>
</figure>

[Open the full-size drawing](examples/public-200/species-rooted.html) · [Download the rooted Newick](examples/public-200/species-rooted.nwk)

One placement worth investigating is *Aquilegia*. After rooting on *Amborella*, *Aquilegia* branches sister to the other 48 ingroup samples. The 0.97 label on that 48-sample clade belongs to the same unrooted split that groups *Aquilegia* with *Amborella*. It measures support for the split; the root itself was supplied by the analyst. Before using this estimate for reconciliation, inspect the contributing gene trees and compare this placement with an independent species phylogeny.

??? example "Reproduce the rooted Newick and HTML drawing with the ToyTree CLI"

    Run these commands from the project directory after the infer-sptree example above. To reproduce the figure from the downloadable unrooted Newick instead, substitute that file for the first input.

    ```bash
    toytree root outgroup \
      -i species-trees/astral-pro/species.nwk \
      -n Amborella_trichopoda \
      -o species-rooted.nwk

    toytree draw \
      -i species-rooted.nwk \
      --ladderize \
      --width 668 \
      --height 1220 \
      --use-edge-lengths false \
      --edge-labels support \
      --edge-labels-format '{:.2f}' \
      --edge-labels-style font-size=9px fill='#36575e' \
      --edge-style stroke='#426d72' \
      --tip-labels-style font-size=13px fill='#183c41' \
      -o species-rooted.html
    ```

## Read the outputs

- `families.tsv` records the source-tree digest, counts and selection for every family and requested method.
- Each method directory contains the submitted gene trees, a reversible tip table, the copy-to-sample mapping, the backend log, its native Newick and Twig's verified `species.nwk`. If ASTER estimates undefined or negative branch lengths, Twig keeps the native output and publishes topology and support alone, recording the reason in the log and receipt.
- `run.json` records the settings, executable checksum, command, eligible family and sample counts, output checksum and completion or failure status. If one method has no eligible families it is skipped. A run with no eligible families for any requested method exits with an error.
- The default estimate is unrooted. Use `--outgroup` with an exact sample present in the fit to establish a biological root before `twig root-gtrees`. A project may also use an independently justified species tree. Compare the species topology with independent evidence before interpreting discordance as transfer.

Continue to [root the 199 gene trees against this reference](root-gtrees.md).

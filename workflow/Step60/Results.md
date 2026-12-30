# Step 60 | Background sensitivity of predicted chemical classes

## Main conclusion

In this *Notobitus affinis* extract, lipids and lipid-like molecules ranked first by integrated area among assigned positive-mode superclasses under all tested processing choices. The estimated fraction varied substantially. The leading negative-mode superclass depended on handling of background and related ions. Report the original profile alongside sensitivity results. Retain the existing analytical inventory and unresolved annotations.

## Suggested Results text

At a ClassyFire superclass prediction threshold of 0.70, 117 of 1,240 positive features and 50 of 540 negative features received assignments. These covered 61.01% and 19.65% of their respective signal totals. Lipids and lipid-like molecules accounted for 27.99% of total positive-ion area and 27.05% after retaining the largest feature from each reviewed within-mode group. The class remained the leading assigned positive superclass in all 35 sensitivity configurations (19.13–33.87% of retained area). The range represents processing choices applied to a single extract.

In negative mode, organic acids and derivatives initially accounted for 6.44% of total signal, followed by organoheterocyclic compounds (4.54%). Removing features flagged for persistent solvent signal reduced the denominator to 32.52% of the original negative area. The two class shares then approached parity (14.14% and 13.96%). Retaining only NEG_A_F0133 from reviewed pair G0006 omitted NEG_A_F0132, which accounted for 0.241% of original negative area. This single change reversed the order (13.50% and 14.07%). The data do not support a stable negative-mode class ranking.

## Why the denominator matters

- The six positive signals near m/z 684–689 at approximately 9.5 min contributed 17.38% of original positive area. Three had different predicted superclasses and three lacked a passing assignment. Their common origin is unresolved. Removing all six increased the lipid-like share to 33.87% solely because the denominator fell. The lipid-like numerator was unchanged.
- Removing both m/z 134.89464 features reduced the negative area total by 15.26%. Classified coverage rose from 19.65% to 23.19% without adding any assignments.
- The combined exclusion and expanded grouping scenario left 735 positive and 317 negative representatives. It retained only 31.92% and 31.42% of original area. Lipid-like signals accounted for 26.19% of retained positive area, equivalent to 8.36% of original positive area. This severe test is unsuitable as a replacement baseline.
- The negative results and background-sensitive areas are descriptive. No technical flag establishes contamination. There are no replicate-based confidence intervals, absolute concentrations or conclusions about nutritional composition. The analyses cannot confirm molecular identities or show pathway activity.

## Reproducible methods

Run **py -3.12 analyze.py** in the extracted folder with pandas, NumPy and Matplotlib. The three inputs are inventory.tsv and coverage.tsv from Step 58, and links.csv from the final audit historical within-polarity relationship table. The program checks six baseline and filter coverage results against Step 58 and verifies that each profile sums to 100% including unclassified area. All input rows are preserved.

Each mode uses five exclusion sets crossed with seven grouping or label choices. The 35 configurations per mode include coincident subsets and reuse the same measurements. They are neither independent replicates nor an estimate of identification probability.

| Exclusion set | Rule |
|---|---|
| All | No exclusion |
| Flag14 | The archived 14 positive background-review flags |
| Focus8 | POS_A_F1255, F1256, F1257, F1270, F1243 and F1271, plus NEG_A_F0317 and F0362 |
| Persistent | Archived persistent blank signal flag |
| Union | Union of Flag14, Focus8 and Persistent |

Individual keeps separate features. Reviewed uses archived provisional groups within each mode. Series also links the six positive focus ions as a hypothetical group. Expanded additionally tests all 45 archived strong chromatographic links labeled adduct, isotope or dimer. Connected components allow indirect links. Neutral-loss links are omitted to avoid grouping possible distinct products. Series and Expanded are exploratory upper bounds on the grouping attempted here. The two negative focus features have distinct retention times and were never forced into a common group.

Groups are built before exclusions. A direct flag removes the entire within-mode component in that scenario, avoiding substitution by another member. Each surviving component contributes its largest sample area once, with ties broken by feature ID. The largest rule uses that feature’s label. The consensus rule additionally withholds labels if multiple different assigned labels occur at that level. Missing labels are never filled from other members. No grouping crosses polarities.

## Output guide

- summary.tsv lists superclass leaders, denominator changes and counts. Excluded counts include group-based exclusions. Collapsed counts cover redundant members of surviving components.
- profiles.tsv includes ClassyFire superclass and class, NPC pathway and class, and unclassified bins. The pct column uses the scenario denominator. The original_pct column uses the unchanged original polarity total. NPC labels are chemical categories.
- groups.tsv lists multi-feature components and superclass conflicts. Root IDs identify components and can differ from the largest representative.
- decisions.tsv tracks every row under each filter and grouping. Classification conflict handling changes labels only. Inventory fields preserve prior flags and naming.
- Step60.svg and Step60.png show six selected configurations. The two panels have different scales. Error bars are omitted because no independent biological replication is inferred.

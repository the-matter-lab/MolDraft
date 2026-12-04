# MolDraft verification results

| Result set | Experiments | Attempts |
| --- | --- | ---: |
| [Paper](paper) | Nine four-tool models and the GPT-6.1 Sol two-tool ablation | 3,000 |
| [Additional models](additional) | GPT-6.2 Astra, Nemotron and Qwen3.8-27B | 900 |

Each group has a per-attempt CSV. Each model directory contains the verification records and all submitted XYZ answers. A missing answer retains its row and counts as a failure. The 300 reference geometries are in [data/xyz](../../data/xyz). Paths in the records are relative to the repository root. The manifest identifies the verifier and its MAPPA dependency.

For `paper_pr14_5`, the paper models, ablation, Nemotron and Qwen3.8-27B received the [original drawing](paper/inputs/paper_pr14_5.png). GPT-6.2 Astra received the [drawing with the Pd–O contact indicated](../../data/png/paper_pr14_5.png). All are scored against the same reference XYZ.

The leaderboard scores for QOTSUQ use the [reference used for scoring](inputs/vsepr_tierC_seesaw_QOTSUQ.xyz). The [current benchmark reference](../../data/xyz/vsepr_tierC_seesaw_QOTSUQ.xyz) places the lower pyrazole substituent as drawn.

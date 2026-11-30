# Complete research backlog

The fixed internal and BDB2020+ RF-Score baselines have been evaluated locally. Independent experiments may proceed alongside the remaining paper-reproduction evaluations. E07 has begun with an exploratory ligand analysis; effort and priority below retain the user's original ratings.

## Current baseline

| ID | Research question | Proposed experiment | Effort | Priority | Status |
|---|---|---|---|---|---|
| E00 | Can we reproduce the LP-PDBBind paper's reported results? | Reconcile benchmark settings with the peer-reviewed journal article and supplement; audit official data; repair and run the RF-Score baseline; compare version-matched metrics, then evaluate the frozen model on the independent benchmark. | To assess | First | Internal and BDB2020+ baselines evaluated locally; author settings and additional paper evaluations remain open |

See [reproduction plan and checklist](README.md) for prerequisites, source issues, and the first-run protocol.

## Independent research backlog

| ID | Research question | Proposed experiment | Effort | Priority | Status |
|---|---|---|---|---|---|
| E01 | Does affinity label quality affect generalization? | Compare training on all labels vs. exact K_d/K_i, using the same clean test set. | Low | High | Deferred |
| E02 | How much does similarity leakage inflate performance? | Compare random, protein-disjoint, scaffold-disjoint, and joint-disjoint splits. | Medium | High | Deferred |
| E03 | How sensitive is performance to similarity thresholds? | Sweep protein sequence similarity thresholds (0.3, 0.5, 0.7). | Medium | High | Deferred |
| E04 | Do Morgan fingerprints adequately measure chemical novelty? | Compare fingerprint radii, Dice vs. Tanimoto similarity, and scaffold overlap. | Low | Medium | Deferred |
| E05 | Can proteins with low sequence similarity have similar binding interactions? | Identify protein pairs with low global sequence identity but high interaction-fingerprint similarity. | High | Medium | Deferred |
| E06 | Does QED filtering introduce chemical selection bias? | Analyze errors across QED, ligand size, and unusual chemical groups. | Low | Medium | Deferred |
| E07 | Does similarity to training data predict model error? | Plot prediction error against nearest-neighbor similarity. | Medium | High | In progress: exploratory ligand analysis |
| E08 | Do interaction fingerprints adequately represent structural similarity? | Compare interaction fingerprints with 3D binding-pocket structural alignment. | High | Medium | Deferred |
| E09 | Does training neighborhood density affect prediction accuracy? | Analyze error against the number of similar training examples. | Medium | Medium | Deferred |

### Later candidate: sequence search and splitting

Compare the paper's global Needleman–Wunsch protein similarity with MMseqs2 sequence search as a complementary similarity audit and possible basis for alternative splits. Record sequence identity, alignment coverage, search sensitivity, and unmatched sequences; compare nearest training neighbors, split membership, retained sample counts, and model performance. Check method differences before interpreting disagreements as violations of the paper's threshold. This candidate is for later stages and has not been started; it can inform E02, E03, and E07.

### Q10 — Interaction similarity methods

**Research question:** How should protein–ligand interaction similarity be defined and evaluated, and which representations are useful for understanding generalization and prediction error?

Treat this as an independent line of research, distinct from reproducing the protein- and ligand-based split criteria. Candidate experiments include the paper-inspired 256-component interaction fingerprint; alternative interaction fingerprints with different atom, residue, or interaction types; different contact distance thresholds and distance bins; and ligand-free 3D binding-pocket structural alignment. These measures capture different properties and need not agree. RF-Score's 81 atom-pair contact counts are prediction features; their potential use as a similarity representation is a separate candidate experiment, not the paper's interaction fingerprint.

For each comparison, define the representation, preparation, similarity score, reference population and failure handling in advance. Compare nearest neighbors and coverage on common eligible complexes, then examine relationships to frozen prediction errors while reporting uncertainty and selection effects. Candidate E05 asks whether proteins with low sequence similarity can share similar interactions; E08 compares fingerprints with pocket alignment; E07 can use these measures in error analysis. These existing IDs retain their original scopes and are not evidence that the experiments have been completed. Concrete protocols and experiment IDs for other candidates remain to be chosen.

The [current interaction method notes](INTERACTION-SIMILARITY-METHOD.md) document the paper-inspired candidate and preliminary preparation checks. Exact author reconstruction is not a prerequisite for this question; make exploratory methods reproducible and report their limitations.

### Later candidate: compare similarity measures as explanations of error

Compare alternative definitions without assuming they are interchangeable: protein sequence identity with coverage or local/pocket sequence similarity; ligand fingerprint radius, Dice versus Tanimoto, and scaffold similarity; and the interaction representations considered under Q10. Specify preparation, parameters, reference cohort, missing inputs and ties for each measure. The paper's interaction fingerprint measures complex interactions, whereas a ligand-free 3D pocket alignment measures a different property.

Join each complex's nearest-training similarity to frozen predictions, and compare error distributions and RMSE across similarity ranges, reporting sample counts and uncertainty. An initial exploratory ligand-only analysis is now available in the [ligand method](LIGAND-SIMILARITY-METHOD.md); its bins were selected before this analysis, but baseline evaluation results had already been inspected. Assess whether measures explain or predict held-out squared errors, including incremental value when protein and ligand similarities are considered together; keep model fitting and metric selection separate from final evaluation. Report coverage and cohort composition, and avoid causal claims or comparisons based solely on different ranges or missing subsets. External or newly held-out evaluation is needed for confirmation. Joint analyses are not yet implemented.

The baseline comparisons have been reviewed with limitations recorded; unresolved author details do not block independent audits. The user has chosen to begin independent research alongside remaining paper evaluations. The peer-reviewed journal supplement specifies ligand QED > 0.2 as a CL1 criterion; before E06, audit how the released flags and selected rows implement it.

Provenance: E01–E09 restored from the user's complete research backlog supplied in this chat. Formatting has been normalized; scientific scope and effort/priority ratings are preserved.

## Plan of action

**Current handoff (2026-11-30):** The ligand tables have been joined to frozen predictions for an exploratory binned error analysis; see the [ligand method](LIGAND-SIMILARITY-METHOD.md) for results and limitations. A six-query protein pilot shows that chain handling can change nearest neighbors; the author's treatment remains unresolved. A 100-ligand interaction conversion feasibility sample found conversion failures and chemical differences, so preparation requires further validation before scaling. See the [protein](PROTEIN-SIMILARITY-METHOD.md) and [interaction](INTERACTION-SIMILARITY-METHOD.md) notes for sample selection, evidence and next steps.

- **Protein next step:** Move ahead with a larger predefined comparison of explicit chain policies, including separator removal, the existing incomplete-coverage rejection baseline, and a defined chain-wise alternative. Compare neighbor identities, scores, coverage, failures and runtime, separating chain-policy effects from sequence-source and category differences. Use the comparison to select clearly labeled exploratory full-cohort calculations; exact author reconstruction is not a prerequisite. Check alignment-order sensitivity and BDB2020+ sequence and category provenance. No full-cohort protein neighbor table exists yet. See the [decision and next step](PROTEIN-SIMILARITY-METHOD.md#decision-and-next-step).
- **Interaction methods (Q10):** Develop and compare candidate representations as a separate question. For the paper-inspired candidate, build a pinned IFPscore environment and reproducible wrapper; audit preparation and chain selection, repeatability, failures and coverage before scaling. Author settings or reference vectors would help comparison but do not gate exploratory work. The three-structure scratch trial is feasibility evidence only, and no cohort-level interaction neighbor table exists yet.

**Verification update:** Protein category rules agree with all released metadata and one saved single-chain example is reproduced. First-optimal alignment identity can depend on sequence order; the script now offers a metadata-order proxy, but historical ordering and colon handling remain unresolved. For interaction, two fresh processes produced identical candidate vectors for three complexes, but SDF-to-PDB conversion lost specified bond stereochemistry in one. Validate preparation and chain selection and seek author settings or reference vectors before scaling. Detailed evidence and limitations are in the method notes.

1. **Data and split audit:** independently recalculate the paper's protein sequence and ligand similarity measures on the selected train, validation, and test cohorts. Report nearest training neighbors, coverage, missing inputs, and any apparent threshold violations; check method and input differences before drawing conclusions. Assess BDB2020+ separately. Identical PDB IDs alone do not establish similarity or its absence. Investigate interaction similarity separately under Q10.
2. **Error analysis (E07):** relate the frozen baseline's per-complex errors to nearest-training similarity. Treat findings as exploratory, especially because internal test and BDB2020+ results have already been inspected.
3. **Evaluation design (E02–E03):** compare random, protein-disjoint, scaffold-disjoint, and jointly controlled splits, and study protein-similarity thresholds. Report split membership, retained samples, and coverage alongside performance; control differences in cohorts when interpreting comparisons.
4. **Training-data policy (E01):** compare all eligible training labels against exact Kd/Ki labels while holding the clean evaluation cohort fixed; report label composition and training coverage.
5. **Feature and model design:** compare the frozen RF-Score baseline with distance-binned atom-pair counts and chemistry-aware interaction descriptors. First hold split, label policy, forest configuration, and seeds fixed; derive any feature selection from training only. Consider ligand and pocket properties and 3D representations later, distinguishing changes in representation from changes in model. The baseline has 81 possible element-pair counts, of which 36 occur in training.

The reproducer branch has evaluated frozen RF-Score on Mpro and EGFR and performed exploratory DeepDTA target inference; see [E00](experiments/E00.md). Continue the remaining model-specific and docked-pose evaluations in parallel with these research stages. They do not need to gate the similarity audit. Preserve the frozen baseline and predefine comparison protocols; repeated use of already inspected evaluation data yields exploratory results, not a fresh final test. More informative features are hypotheses, not established improvements. MMseqs2 remains a later candidate as specified above.

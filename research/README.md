# MITUS manuscript experiments: consolidated review record

**Status: completed exploratory runs, not a merge candidate.** This is a single index to the six December 11 research refs. The model maintainer's implementation and published/deployed release remain authoritative. No new production architecture is proposed here.

## Frozen references

| Purpose | Ref / commit | Evidence |
|---|---|---|
| Original California replay | research/ca-original-parity-20261211 @ f9c0299d3dd393d7ba37d576ea8c7059e0ecb259 | [run 48836670487](https://github.com/TheResilientCollective/MITUS/actions/runs/48836670487) |
| Initial CA target refresh | research/ca-case-refresh-20261211 @ 60967700cbc10665e09e1c1269cecfb6fbdcfa80 | [run 48851185643](https://github.com/TheResilientCollective/MITUS/actions/runs/48851185643) |
| CA matched control / refresh / population penalty | research/ca-demography-ablation-20261211 @ 518d0f5f1f06e5b4b23484726e328030c4278acd | [run 48853125673](https://github.com/TheResilientCollective/MITUS/actions/runs/48853125673) |
| SD archived replay and refits | research/sd-calibration-audit-20261211 @ f6001c8debb75e061c681c801def4066d9a48ebf | private research execution 16e97408-08b1-4b27-96a0-e02163f9584b |
| Exploratory structural sensitivity | research/matched-structural-audit-20261211 @ 039132eec8c00d915792f7873f9b7b777edf2216 (private execution), e2cc7a56c45b81cce100d0b8116aa34e9cb60c84 (CA CI) | private execution c689efd9-105a-4867-9bda-a822031ac839; [independent CA run 48868224824](https://github.com/TheResilientCollective/MITUS/actions/runs/48868224824), artifact 16566908086 |
| Public ACS age/nativity data | research/age-nativity-data-20261211 @ ace2f04d3758d65de5fc63cf9a104a0c8fd1e009 | [run 48868553158](https://github.com/TheResilientCollective/MITUS/actions/runs/48868553158), artifact 16566627356 |

Original replay branches from original tabby2 2684fdf150422b98ba3f3800fd4388de4580d5a1 and adds a workflow only; **never merge this divergent historical ref into the adapted model**. All other experiment refs descend from rsims-wrapper e44acff2789fc9037f8cf33e1a2243e4f315b804. The first CA refresh is superseded by the matched ablation. The structural experiment inherits the SD audit Dockerfile and fetcher. The five adapted research refs change only experiment scripts, workflows and Dockerfile; the structural script temporarily patches C++ and R inside the build.

## Reproduction

Public CA workflow builds R 4.2.3 and pinned MITUS, runs the research-only patch, retrieves Census Vintage 2025 and executes the structural script with MITUS_RESEARCH_SCOPE=CA. See .github/workflows/structural-ca-check.yml. The private county run uses the seven exact checksum-verified inputs; see research/sd_fetch.py. Do not publish or repackage those files without authorisation. Raw county outputs are on the existing private research volume under /data/sd-calibration-20261211/structural. CI artifacts have finite retention; download and archive the public artifacts with the study record (CA structural expires 2027-01-10, ACS 2027-03-11). Do not treat a branch or workflow success flag as scientific validation.

## What the experiments establish

- Original and adapted CA notifications and archived SD primary outputs can be reproduced within numerical tolerance. This is not full-output parity.
- Restricted refits exhausted their budgets. On 2024–25 notification holdbacks, every tested 2023 structural arm underperformed a last-observation persistence benchmark in both locations.
- All four structural batches (CA and SD, cutoffs 2023 and 2025) finished, including 24 paired screening sensitivities. The independent CA CI reproduces the CA numerical results. The 2025 arms fit 2024–25, so their residuals are not held-out performance.
- County intervention results are highly sensitive to starting parameters and structural assumptions. No confidence intervals or policy-ready estimates follow from these exercises.

## Architecture review / disposition

The monthly migration array and global option hook in structural_patch.py were diagnostic scaffolding, not an acceptable production API. They overlap with existing maintainer issues #21 (migration), #36 (post-2010 and pandemic curves), #18 (input projection), #23 (input/parameter provenance). Do **not** cherry-pick the patch into maintained branches. Other issues #20, #24, #25, #29, #37 and #39 remain relevant. Prefer the package's documented model_load, calib_targets, optim_b_st, calib_fit_for, plot_calib_fit and native ResilientSims workflows rather than bespoke replacements. A genuine implementation should expose validated, explicit, versioned model inputs, distinguish domestic/net international migration from gross arrival flow, preserve nativity and age detail, tie fitted parameters to an exact data and code manifest, and have maintainer-reviewed regression tests.

The exploratory correction is a common monthly population residual fitted sequentially to annual population, not an estimated migration flow. Extrapolating its last three values is a sensitivity assumption. July population targets are not necessarily the same time point as model output. Driver profiles are fitted to annual aggregate cases, not to age/nativity or arrival observations; changing arrival volume after fitting the residual breaks the exact demographic constraint. The cutoff fits use retrospective revised data and different starting vectors across vintages. They do not establish identification, convergence, or a controlled code-only/geography-only causal comparison. No alternative candidate should replace the deployed calibration on this evidence.

**Maintainer handoff:** preserve these frozen refs as reproducibility records, do not create additional experimental branches or merge them. Review existing issues and the paper's scientific scope first. Any durable implementation should follow the maintainer's branch/PR conventions and be reviewed as a single small change for an agreed issue. Archive or delete experimental refs only after artifacts and commits are preserved and the maintainer agrees.

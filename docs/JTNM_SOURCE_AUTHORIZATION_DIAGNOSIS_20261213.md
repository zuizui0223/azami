# JTNM protected-source authorization diagnosis — 2026-12-13 JST

Read-only investigation of existing workflow metadata, YAML and historical logs; no protected asset request, new restoration, permission change, credential substitution, workflow dispatch or release publication. No new biological result.

## Evidence
PR301 head 5184e856c30d33c3eb75b0ad7a6c49e8fb7c0e36, open. Workflow .github/workflows/jtnm-regional-native-calibration.yml uses GITHUB_TOKEN via GH_TOKEN, workflow permissions contents: read / actions: read, and sequential set -euo pipefail restoration of the original metadata release asset, measurements release asset and authority workflow archive, with a SHA256 check immediately after each download.

| Workflow run / job | UTC restoration evidence | Actual token Contents | Actions | Result |
|---|---|---|---|---|
| PR300 49045681482 / 150862395741 | 2026-12-13 00:27:46.773 metadata OK, 00:27:49.859 measurements OK, 00:27:51.480 authority OK | write | read | success |
| PR301 49045950783 / 150863300252 (CA) | 2026-12-13 00:30:39.927 HTTP403 | read | read | failure before first checksum confirmation |
| PR301 49045950783 / 150863300529 (CV) | 2026-12-13 00:30:36.783 HTTP403 | read | read | failure before first checksum confirmation |
| PR310 49059966797 / 150908968654 | 2026-12-13 03:19:25.213 metadata OK, 03:19:26.580 measurements OK, 03:19:27.710 authority OK | write | read | success |

All four jobs have the identical three original acquisition endpoints. Both failed jobs passed numerical contracts, then failed in source restoration and skipped calibration and artifact upload. No first checksum success in either failure. With shell fail-fast and gh reporting the error, the first release-asset retrieval is the strongest identified failure location. No evidence of decryption or analysis failure. Successful jobs bracket failed jobs temporally. Contents permission is the identified difference, not a proven controlled causal contrast; other access policies and release state may matter.

GitHub's official REST documentation normally specifies Contents read for retrieving release assets (https://docs.github.com/en/rest/releases/assets#get-a-release-asset). The releases listing documentation distinguishes draft-release visibility for users with push access (https://docs.github.com/en/rest/releases/releases#list-releases). Draft/protected release visibility is a plausible explanation of these logs but actual release state has not been verified. Repository is public, so do not publish draft releases or change repository visibility as a remedy. Connector repository permissions are not the workflow token's permissions.

## Owner authorization gate
Before further source execution, owner/administrator must verify the intended release asset visibility and authorize the exact original source restoration for the JTNM job. If existing draft-release policy requires it, the candidate change is job-scoped permissions under jobs.calibration: contents: write, actions: read, while keeping workflow-wide defaults read-only. This broadens that job's write capability and is a proposal only, not applied or proven sufficient. Prefer the least privilege supported by the owner-approved source policy. No global permission change, new token, publication, secret rotation, hash change, or alternate download path. Do not request the user's secrets in chat. Once authorized, keep source IDs and cryptographic checks fixed, test the original restoration gate, stop on any remaining denial. Prepared direct integrations still need deployment into the pinned authorized runner environments and empirical verification; old PR301 calibration and direct same-support estimation are distinct runs.

Code-only status remains source-free verified: four source files compile, 216 synthetic integrated cases / 576 summaries, 212824 legacy rows exactly reproduced (see JTNM_PINNED_RUNNER_PATH_AUDIT_20261213.md). This diagnosis closes the permission hypothesis search pending owner decision, not empirical analysis. Original workflows, Part I, main and manuscript unchanged.

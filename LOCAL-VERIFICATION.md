# Local verification

Run checks on local hardware. Do not enable GitHub Actions, hosted jobs, artifact uploads or paid storage without explicit approval. Keep scripts, compact results, certificates and reproduction steps in version control. Earlier instructions referring to hosted checks are historical.

## Getting started

Use a disposable local checkout with the project dependencies installed. Run these initial checks from the repository root. Review resource requirements before starting longer computations.

```sh
set -e
python3 scripts/run_checks.py
python3 scripts/build_papers.py
python3 scripts/verify_bound.py
```

## Reproducing additional checks

The archived recipes below record exact dependency versions where pinned, test selections and build options. Use the relevant local commands with the indicated working directories. Omit runner setup, credentials, publication, repository writes and artifact uploads. Keep outputs locally and compare them with the checked-in references.

- [check.yml](https://github.com/long-mathematics/friend-tree-growth/blob/15f8e4b07d538f532b04590c45df68002596ccc7/.github/workflows/check.yml)
- [full-certificate.yml](https://github.com/long-mathematics/friend-tree-growth/blob/15f8e4b07d538f532b04590c45df68002596ccc7/.github/workflows/full-certificate.yml)

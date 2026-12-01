# Phase 1 — WSL2 Ubuntu & MMseqs2 Setup Record

**Setup Date:** 2026-12-01  
**Pre-Install Free Disk Space:** `C:/` 148.95 GB free, `D:/` 41.46 GB free, `E:/` 18.84 GB free  
**Windows Python Environments:** All existing Windows environments (`Python 3.13.1`, `3.12.0`, `3.11.9`, and `artifacts/envs/thermompnn`) left untouched. Docker was **not** installed.

---

## 1. Exact Setup Commands Executed

1. Checked WSL2 and disk space:
   ```powershell
   wsl --status
   wsl -l -v
   wsl --list --online
   ```
2. Installed Ubuntu in WSL2 non-interactively:
   ```powershell
   wsl --install -d Ubuntu --no-launch
   ```
   Installed **Ubuntu 26.04.1 LTS (Resolute Raccoon)** on WSL2 kernel `6.6.87.2-microsoft-standard-WSL2`.
3. Installed `mmseqs2` inside WSL2 Ubuntu:
   ```powershell
   wsl -d Ubuntu -u root -- bash -c "apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y mmseqs2"
   ```
   Installed package: **`mmseqs2` `18-8cc5c+ds-1`** (amd64, Ubuntu `resolute/universe`, MIT License upstream).

---

## 2. Verification & Test Clustering Check

Verified version and ran a 3-sequence test clustering check (`--min-seq-id 0.3 -c 0.8 --cov-mode 0`):

```bash
mmseqs version
# Output: 18-8cc5c+ds-1

mmseqs easy-cluster /tmp/test_enz.fasta /tmp/mmseqs_test/res /tmp/mmseqs_tmp --min-seq-id 0.3 -c 0.8 --cov-mode 0 -v 1
```

Observed `res_cluster.tsv`:
```text
seq1_b	seq1_b
seq1_b	seq1_a
seq2_diff	seq2_diff
```
Identical sequences (`seq1_a`, `seq1_b`) clustered together; dissimilar sequence (`seq2_diff`) remained in an independent cluster.

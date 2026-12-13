# Autonomous Mathematical Discovery Experiment (`chinou-kaimei` / `prime_research`)

> **Status / Disclaimer:** These candidate mathematical results, proofs, scripts, and data were autonomously generated during a ~48-hour unguided run and **have not yet been independently verified**. This repository preserves the raw research workspace as-is for inspection and evaluation.

---

## Background

I am an AI researcher based in Japan, conducting an independent experiment on autonomous mathematical discovery.

I ran **GPT-6.3 Astra** in **Codex Persistent mode** for approximately **48 hours** without intervening in its research process.

The model independently generated over 500 chapters of mathematical research (543 markdown files in `prime_research/proofs/`), including candidate results in analytic number theory (such as prime gap distributions, sieve moments, and reduced-residue fraction asymptotics) that may improve upon existing published bounds.

These results have not yet been independently verified. However, I believe the research process itself may be valuable for evaluating the capabilities and limitations of long-horizon autonomous AI research.

Unfortunately, I have reached my current usage limits and cannot continue the verification process.

Would OpenAI be interested in reviewing this experiment and potentially providing research credits or temporary extended access?

I would be happy to share the original prompts, research records, execution logs, and candidate mathematical results for evaluation.

---

## Repository Structure (`prime_research/`)

The `prime_research/` directory contains the full experimental workspace uploaded as-is:

| Path | Description |
| --- | --- |
| `prime_research/proofs/` | 543 research chapters in Japanese Markdown (`01_forward.md` through `539_triple_scale.md`, including `12b`, `21b`, `48b`, `48c`). |
| `prime_research/src/` – `src20/` | Iterative Python and C++ research implementations across exploration stages. |
| `prime_research/tests/` | Test scripts (`test_research.py`, `test_v2.py` – `test_v8.py`, etc.). |
| `prime_research/checks/` | Verification scripts, witness artifacts, and check outputs. |
| `prime_research/logs/` | Execution, development, and evaluation logs (`dev_*.txt`, `eval_*.txt`, etc.). |
| `prime_research/data/` | Numerical datasets and evaluation results (`.npy`, `.npz`, `.jsonl.gz`). |
| `prime_research/lab/` | Scratch lab environment containing research notes (`notes*.md`), arXiv reference texts/PDFs, compiled binaries/libraries, local Python site-packages (`lab/site/`), and `lab/primecount91/` (originally from `kimwalisch/primecount`, included here as plain files). |
| `prime_research/requirements.txt`, `requirements-v5.txt` | Recorded Python package versions (`numpy`, `python-flint`, `gmpy2`, `scipy`). |

---

## 日本語概要

日本を拠点とする AI 研究者として、自律的な数学的発見（Autonomous Mathematical Discovery）に関する個人実験を行いました。

**GPT-6.3 Astra（Codex Persistent mode）** を人手による介入なしで約 **48 時間** 連続稼働させたところ、解析的整数論（素数間隔、篩法モーメント、既約分数の漸近評価など）に関する候補結果を含む **500 章以上（543 ファイル）** の研究ノートと検証コード・実験データが自律生成されました。

- これらの数学的結果は**まだ第三者による独立検証が完了していません**。
- 長期自律型 AI 研究の能力および限界を評価する材料として、生成された研究プロセス・ログ・コード・データ一式をそのままの形で公開しています。

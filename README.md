# aletheia

Give an AI agent a simple somatic mutation caller and let it experiment autonomously. It modifies the code, runs the caller on test data, checks if the F1 score improved, keeps or discards, and repeats. You wake up in the morning to a log of experiments and (hopefully) a better mutation caller.

The core idea is that you're not touching the Python files like you normally would as a researcher. Instead, you are programming the `program.md` Markdown file that provides context to the AI agent and sets up your autonomous research org.

Inspired by [karpathy/autoresearch](https://github.com/karpathy/autoresearch).

## How it works

The repo has a few key files:

- **`prepare.py`** — fixed evaluation harness. Runs the mutation caller and computes F1 score against ground truth. Do not modify.
- **`workspace/mutation_call.py`** — the mutation caller the agent edits. Algorithm, filtering, thresholds — everything is fair game. **This file is edited and iterated on by the agent**.
- **`program.md`** — instructions for the agent. **This file is edited and iterated on by the human**.
- **`test_data/`** — simulated tumor/normal BAMs, reference genome, and ground truth VCF. Fixed.

The metric is **F1 score** (harmonic mean of precision and recall) — higher is better. Each experiment runs within a **fixed 5-minute time budget**.

## Quick start

**Requirements:** Python 3.10+, `bwa`, `samtools`, `wgsim`.

```bash
# 1. Generate test data (reference genome, mutations, FASTQs, BAMs)
bash test_data/setup.sh

# 2. Set up workspace venv and install pysam
python -m venv workspace/venv
workspace/venv/bin/pip install pysam

# 3. Run the baseline mutation caller and evaluate
workspace/venv/bin/python -c "from prepare import evaluate_f1; print(f'F1: {evaluate_f1():.4f}')"
```

## Running the agent

Spin up your Claude/Codex or whatever you want in this repo, then prompt something like:

```
Have a look at program.md and let's kick off a new experiment! Let's do the setup first.
```

The agent will read `program.md`, set up a branch, and start autonomously iterating on `workspace/mutation_call.py` to improve the F1 score.

## Project structure

```
prepare.py                — fixed evaluation harness (do not modify)
program.md                — agent instructions
workspace/
  mutation_call.py        — mutation caller (agent modifies this)
  venv/                   — Python virtual environment (agent manages)
  experiment_log.md       — narrative log of experiments (agent writes)
test_data/
  setup.sh                — one-command test data generation
  generate_test_data.py   — generates reference, mutations, FASTQs
  align_reads.sh          — aligns FASTQs to BAMs with bwa mem
  reference.fa            — simulated 1 Mb reference genome
  true_mutations.vcf      — 50 ground truth somatic SNVs
  tumor_test.bam          — tumor reads (~30x, VAF~0.5)
  normal_test.bam         — normal reads (~30x)
pyproject.toml            — project metadata
```

## Design choices

- **Workspace isolation.** The agent works entirely in `workspace/`. It can install packages, add files, and modify the caller freely. The evaluation harness and test data are read-only.
- **Fixed time budget.** Each experiment runs within 5 minutes. This makes experiments directly comparable regardless of what the agent changes.
- **Simple metric.** F1 score against ground truth. One number, easy to compare.

## License

MIT

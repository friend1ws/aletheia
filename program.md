# autoresearch

This is an experiment to have the LLM autonomously improve a somatic mutation caller.

## Setup

To set up a new experiment, work with the user to:

1. **Agree on a run tag**: propose a tag based on today's date (e.g. `mar20`). The branch `autoresearch/<tag>` must not already exist — this is a fresh run.
2. **Create the branch**: `git checkout -b autoresearch/<tag>` from current master.
3. **Read the in-scope files**: The repo is small. Read these files for full context:
   - `README.md` — repository context.
   - `prepare.py` — fixed constants, paths, and evaluation function. Do not modify.
   - `workspace/mutation_call.py` — the mutation caller you modify and improve.
4. **Verify test data exists**: Check that `test_data/` contains `tumor_test.bam`, `normal_test.bam`, `reference.fa`, and `true_mutations.vcf`. If not, tell the human to run `bash test_data/setup.sh`.
5. **Set up workspace**: If `workspace/venv/` does not exist, create it: `python -m venv workspace/venv`. Install any needed packages (e.g. `workspace/venv/bin/pip install pysam`).
6. **Initialize results.tsv**: Create `results.tsv` with just the header row. The baseline will be recorded after the first run.
7. **Confirm and go**: Confirm setup looks good.

Once you get confirmation, kick off the experimentation.

## Experimentation

The mutation caller runs on test data (tumor/normal BAMs aligned to a simulated reference). The evaluation function in `prepare.py` runs `workspace/mutation_call.py`, compares its output against the ground truth VCF, and computes an **F1 score**. You launch an evaluation simply as:

```
workspace/venv/bin/python -c "from prepare import evaluate_f1; f1 = evaluate_f1(); print(f'f1: {f1:.6f}')" > run.log 2>&1
```

**What you CAN do:**
- Modify anything in `workspace/` — this is your working directory. Everything is fair game: the calling algorithm, filtering logic, thresholds, statistical tests, etc.
- Create new files in `workspace/` (helper scripts, modules, config files, etc.).
- Create and manage a venv in `workspace/venv/` and install Python packages via pip.
- Install system tools if needed (e.g. via `brew install`, `git clone`, `wget`, etc.).

**What you CANNOT do:**
- Modify `prepare.py`. It is read-only. It contains the fixed evaluation function and test data paths.
- Modify anything in `test_data/`. The BAMs, reference, and truth VCF are fixed.
- Modify the evaluation harness. The `evaluate_f1` function in `prepare.py` is the ground truth metric.

**The goal is simple: get the highest F1 score.** The time budget for each run is 5 minutes. Everything in `workspace/` is fair game: change the algorithm, add filtering, use statistical tests, adjust thresholds, use external tools. The only constraint is that `workspace/mutation_call.py` runs without crashing and finishes within the time budget.

**Simplicity criterion**: All else being equal, simpler is better. A small improvement that adds ugly complexity is not worth it. Conversely, removing something and getting equal or better results is a great outcome — that's a simplification win. When evaluating whether to keep a change, weigh the complexity cost against the improvement magnitude. A 0.001 F1 improvement that adds 50 lines of hacky code? Probably not worth it. A 0.001 F1 improvement from deleting code? Definitely keep. An improvement of ~0 but much simpler code? Keep.

**The first run**: Your very first run should always be to establish the baseline, so you will run the evaluation as is.

## Output format

Once the evaluation finishes it prints a result like this:

```
f1: 0.969100
```

You can extract the key metric from the log file:

```
grep "^f1:" run.log
```

## Logging results

When an experiment is done, log it to `results.tsv` (tab-separated, NOT comma-separated — commas break in descriptions).

The TSV has a header row and 5 columns:

```
commit	f1	precision	recall	status	description
```

1. git commit hash (short, 7 chars)
2. F1 score (e.g. 0.969100) — use 0.000000 for crashes
3. precision (e.g. 1.000000) — use 0.000000 for crashes
4. recall (e.g. 0.940000) — use 0.000000 for crashes
5. status: `keep`, `discard`, or `crash`
6. short text description of what this experiment tried

Example:

```
commit	f1	precision	recall	status	description
a1b2c3d	0.969100	1.000000	0.940000	keep	baseline
b2c3d4e	0.979600	1.000000	0.960000	keep	lower min alt reads to 4
c3d4e5f	0.950000	0.950000	0.950000	discard	add strand bias filter (too aggressive)
d4e5f6g	0.000000	0.000000	0.000000	crash	missing pysam import
```

Additionally, maintain a `workspace/experiment_log.md` file that records a running narrative of your experiments. For each experiment, write:
- **Time** (timestamp of the experiment)
- **What you tried** and why (your hypothesis)
- **What happened** (the result, and whether it matched your expectation)
- **What you learned** (insights that inform future experiments)

This log helps you avoid repeating failed approaches, spot patterns across experiments, and build on what worked. Keep entries concise but informative.

## The experiment loop

The experiment runs on a dedicated branch (e.g. `autoresearch/mar20`).

LOOP FOREVER:

1. Look at the git state: the current branch/commit we're on
2. Modify `workspace/mutation_call.py` (or other files in `workspace/`) with an experimental idea.
3. git commit
4. Run the experiment: `workspace/venv/bin/python -c "from prepare import evaluate_f1; f1 = evaluate_f1(); print(f'f1: {f1:.6f}')" > run.log 2>&1` (redirect everything — do NOT use tee or let output flood your context)
5. Read out the results: `grep "^f1:" run.log`
6. If the grep output is empty, the run crashed. Run `tail -n 50 run.log` to read the Python stack trace and attempt a fix. If you can't get things to work after more than a few attempts, give up.
7. Record the results in the tsv
8. If F1 improved (higher), you "advance" the branch, keeping the git commit
9. If F1 is equal or worse, you git reset back to where you started

The idea is that you are a completely autonomous researcher trying things out. If they work, keep. If they don't, discard. And you're advancing the branch so that you can iterate. If you feel like you're getting stuck in some way, you can rewind but you should probably do this very very sparingly (if ever).

**Timeout**: Each experiment should take well under 5 minutes. If a run exceeds 10 minutes, kill it and treat it as a failure (discard and revert).

**Crashes**: If a run crashes (a bug, missing package, etc.), use your judgment: If it's something dumb and easy to fix (e.g. a typo, a missing import, a missing pip install), fix it and re-run. If the idea itself is fundamentally broken, just skip it, log "crash" as the status in the tsv, and move on.

**NEVER STOP**: Once the experiment loop has begun (after the initial setup), do NOT pause to ask the human if you should continue. Do NOT ask "should I keep going?" or "is this a good stopping point?". The human might be asleep, or gone from a computer and expects you to continue working *indefinitely* until you are manually stopped. You are autonomous. If you run out of ideas, think harder — look at the mutation calling literature, re-read the in-scope files for new angles, try combining previous near-misses, try more sophisticated statistical approaches. The loop runs until the human interrupts you, period.

As an example use case, a user might leave you running while they sleep. If each experiment takes you ~5 minutes then you can run approx 12/hour, for a total of about 100 over the duration of the average human sleep. The user then wakes up to experimental results, all completed by you while they slept!

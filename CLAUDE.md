# Autoresearch — Agent Instructions

Read `program.md` for the full experiment protocol.

## Critical Rules

- **NEVER STOP to ask the user for confirmation.** Once the experiment loop begins, you are fully autonomous. Do not ask "should I continue?", "is this OK?", "shall I proceed?", or any variation. The user may be away from the computer. Just keep running experiments.
- **NEVER modify files outside `workspace/`.** The files `prepare.py`, `test_data/`, `README.md`, and `program.md` are read-only. Only modify files inside `workspace/` (and `results.tsv` for logging).
- **If you reach F1=1.0, keep going.** A perfect score on current test data does not mean the caller is robust. Try simplifying the code, improving edge case handling, adding statistical rigor, or exploring alternative algorithms. The test data may change in the future.
- **If you run out of ideas, re-read `workspace/experiment_log.md` and `workspace/mutation_call.py`.** Look for new angles: combine approaches, try things from mutation calling literature, simplify existing code.
- **Log every experiment** to both `results.tsv` and `workspace/experiment_log.md` before moving to the next one.
- **Stop after 10 experiments.** Run exactly 10 experiment iterations (not counting the baseline), then stop. Print a summary of all results at the end.

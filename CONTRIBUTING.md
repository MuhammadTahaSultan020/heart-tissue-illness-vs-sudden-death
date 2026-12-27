# Contributing

Issues and pull requests are welcome. Please:

- Keep group definitions tied to the Hardy scale categories in the README.
- Report any new numbers with the exact script, seed and package versions
  that produced them (`requirements.txt` / `environment_R.yml`).
- Do not commit downloaded count matrices (`data/raw/` is gitignored);
  the scripts fetch them from recount3.
- Run the smoke tests before opening a PR: `python -m pytest tests/ -q`.

# LOG: what the AI got wrong

One entry per incident. Short is fine.

| Time | Who | What the AI did wrong | How we caught it | What we did |
|---|---|---|---|---|
| 2026-11-30 | builder | Claude gave `.venv/bin/python -m pytest -q` without saying it must run from `A-cavity/` | command failed from repo root: "No such file or directory" | ran it from `A-cavity/`; SPEC already says to run everything from there |

# RGD26: hands-on challenges

FSG Research Group Day 2026, Falun. Led by Marco Laudato. Day 1, 14.00–17.00; presentations Day 2, 08.30.

| Folder | Challenge | People |
|---|---|---|
| [`A-cavity/`](A-cavity/) | Lid-driven cavity | 3 |
| [`B-slip/`](B-slip/) | Effective slip on a striped superhydrophobic surface | 4 |
| [`C-burgers/`](C-burgers/) | Inferring viscosity from noisy data | 4 |

Start with the README in your group's folder. It has the problem, the roles, the timeline and the presentation outline.

## Working in a shared repository

- **Stay in your own folder.** Then the three groups never get in each other's way.
- **Pull before you push:** `git pull --rebase`, then `git push`.
- Run your code from inside your folder, for example `cd B-slip && pytest`.
- Do not commit large files (simulation output, model checkpoints): save them in `results/`, which ignores `.png` and `.npz`.

## Software

Python 3.10+ with the packages in your folder's `requirements.txt`:
`pip install -r <folder>/requirements.txt`

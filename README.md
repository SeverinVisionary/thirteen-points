# How Few Different Triangles: complete proof and programs

Supplement to the paper "How Few Different Triangles Can Thirteen Points Make?" by Hanyu Yang.

**Result.** For up to thirteen points in the plane, not all on one line, no set forms fewer different triangles than the regular polygon with the same number of points.

The paper explains the result and the idea of the proof. This repository has the rest.

## Files

- `proof/triangles-proof.pdf`: the complete proof. The LaTeX source is next to it.
- `programs/`: the programs, the data and their description, `programs/README.md`.
- `SHA256SUMS`: checksums of all files. `./check_files.sh` compares them.

## Check the computer part

Run `cd programs && ./verify.sh WORKDIR`. Time: about an hour and a quarter on four cores; `quick` takes a quarter of an hour. What each step needs is in `programs/README.md`.

## How this was made

The arguments, the programs and the text were produced by large language models (Claude, by Anthropic), directed by the author, and reviewed by such models. No person has checked the proof. It has not been peer reviewed.

## Licence

Everything in `programs/`: MIT. Everything else: CC BY 4.0. See `LICENSE`.

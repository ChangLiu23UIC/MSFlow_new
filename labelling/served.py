"""The answers of the model server (MSFLOW_DAG_URL) for a split of the tuning examples, held to each task's schema.

    python labelling/served.py 100-papers served [--split test]   -> <folder>/tune/run/<split>_served.jsonl

This is the model as MSFlow uses it: llama.cpp makes the answer fit the schema. The untuned model has to
be measured this way, because the prompts do not spell the schema out and it answers in other shapes
without it. An example already answered is passed over.
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import trainset  # noqa: E402
from msflow import analyses  # noqa: E402


def main() -> None:
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    folder, name = Path(sys.argv[1]).resolve(), sys.argv[2]
    split = sys.argv[sys.argv.index("--split") + 1] if "--split" in sys.argv else "test"
    rows = [json.loads(line) for line in (folder / "tune" / "data" / f"{split}.jsonl").read_text(encoding="utf-8").splitlines()]
    target = folder / "tune" / "run" / f"{split}_{name}.jsonl"
    target.parent.mkdir(parents=True, exist_ok=True)
    done = {(a["accession"], a["task"]) for a in map(json.loads, target.read_text(encoding="utf-8").splitlines())} if target.exists() else set()
    with open(target, "a", encoding="utf-8") as f:
        for n, row in enumerate(rows, 1):
            if (row["accession"], row["task"]) in done:
                continue
            started = time.time()
            try:
                output = analyses.ask_model([{"role": "system", "content": row["system"]}, {"role": "user", "content": row["user"]}],
                                            trainset.SCHEMAS[row["task"]])
            except Exception as error:            # counted as a wrong answer by the scorer
                output = f"FAILED: {str(error)[:200]}"
            f.write(json.dumps({"accession": row["accession"], "task": row["task"], "output": output}, ensure_ascii=False) + "\n")
            f.flush()
            print(f"{n}/{len(rows)} {row['accession']} {row['task']} {time.time() - started:.0f} s {output[:60]!r}", flush=True)


if __name__ == "__main__":
    main()

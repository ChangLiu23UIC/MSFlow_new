"""Tune Gemma (LoRA) on the examples of labelling/trainset.py, and write its answers for the held-out papers.

Run with the Python that has torch and peft (Paper_model's), one model process at a time:

    PY=G:/UIC_PHD/Paper_model/.venv-win/Scripts/python.exe
    $PY labelling/tune.py 100-papers --dry-run                 token lengths and one example, no GPU
    $PY labelling/tune.py 100-papers                           train -> 100-papers/tune/run/{best,last}
    $PY labelling/tune.py 100-papers --answers base            the untuned model's answers for test.jsonl
    $PY labelling/tune.py 100-papers --answers best            the tuned model's
    python labelling/score.py 100-papers                       both against the held-out papers

The model loader, the loss and the batching are Paper_model's (train_lora.py): they hold what it took to
fit Gemma 4 E4B on a 16 GB card under Windows. --paper-model, or MSFLOW_PAPER_MODEL_DIR, says where it is.
"""
import argparse
import json
import math
import os
import random
import sys
import time
from pathlib import Path


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def prompt(tok, row: dict) -> str:
    return tok.apply_chat_template([{"role": "system", "content": row["system"]}, {"role": "user", "content": row["user"]}],
                                   tokenize=False, add_generation_prompt=True, enable_thinking=False)


def encode(tok, row: dict, eos: int) -> dict:
    """The prompt and the answer as token ids; only the answer and the end of turn carry loss."""
    asked = tok(prompt(tok, row), add_special_tokens=False)["input_ids"]
    answer = tok(row["target"], add_special_tokens=False)["input_ids"] + [eos]
    return {"input_ids": asked + answer, "labels": [-100] * len(asked) + answer}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("--paper-model", default=os.getenv("MSFLOW_PAPER_MODEL_DIR") or "G:/UIC_PHD/Paper_model")
    ap.add_argument("--model", help="the base model's folder (default: <paper-model>/models/gemma-4-E4B-it)")
    ap.add_argument("--out", help="default: <folder>/tune/run")
    ap.add_argument("--max-len", type=int, default=8192, help="examples with more tokens are left out")
    ap.add_argument("--epochs", type=float, default=4)
    ap.add_argument("--grad-accum", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--lora-r", type=int, default=16)
    ap.add_argument("--eval-every", type=int, default=13, help="optimizer steps between looks at the val loss")
    ap.add_argument("--limit", type=int, help="train examples (to try the script)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--answers", metavar="ADAPTER", help="no training: answer SPLIT with 'base' or with OUT/<ADAPTER>")
    ap.add_argument("--split", default="test")
    ap.add_argument("--max-new", type=int, default=1800)
    args = ap.parse_args()

    sys.path.insert(0, str(Path(args.paper_model).resolve()))
    import train_lora as tl
    from transformers import AutoTokenizer

    data = Path(args.folder).resolve() / "tune" / "data"
    out = Path(args.out or Path(args.folder).resolve() / "tune" / "run")
    out.mkdir(parents=True, exist_ok=True)
    base = args.model or str(Path(args.paper_model) / "models" / "gemma-4-E4B-it")
    tok = AutoTokenizer.from_pretrained(base)
    eos = tl.turn_end(tok)
    pad = tok.pad_token_id if tok.pad_token_id is not None else eos
    logf = open(out / "train.log", "a", encoding="utf-8")

    def log(message: str) -> None:
        line = f"[{time.strftime('%H:%M:%S')}] {message}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    import torch
    from torch.nn.attention import SDPBackend, sdpa_kernel
    # As in train_lora.py: prefer the cuDNN attention kernel, and keep the allocator off the display's share of the card.
    priority = sdpa_kernel([SDPBackend.CUDNN_ATTENTION, SDPBackend.FLASH_ATTENTION, SDPBackend.EFFICIENT_ATTENTION,
                            SDPBackend.MATH], set_priority=True)

    if args.answers:
        from peft import PeftModel
        rows = read(data / f"{args.split}.jsonl")
        model = tl.load_model(base, torch)
        if args.answers != "base":
            model = PeftModel.from_pretrained(model, str(out / args.answers)).merge_and_unload()
        model.eval()
        target = out / f"{args.split}_{args.answers}.jsonl"
        done = {(r["accession"], r["task"]) for r in read(target)} if target.exists() else set()
        with open(target, "a", encoding="utf-8") as f:
            for n, row in enumerate(rows, 1):
                if (row["accession"], row["task"]) in done:
                    continue
                ids = tok(prompt(tok, row), add_special_tokens=False, return_tensors="pt")["input_ids"].to("cuda")
                started = time.time()
                with torch.no_grad():
                    made = model.generate(input_ids=ids, attention_mask=torch.ones_like(ids), max_new_tokens=args.max_new,
                                          do_sample=False, eos_token_id=eos, pad_token_id=pad)
                text = tok.decode(made[0, ids.shape[1]:], skip_special_tokens=True)
                f.write(json.dumps({"accession": row["accession"], "task": row["task"], "output": text}, ensure_ascii=False) + "\n")
                f.flush()
                log(f"{args.answers} {n}/{len(rows)} {row['accession']} {row['task']} {time.time() - started:.0f} s")
        return

    sets = {}
    for part in ("train", "val"):
        rows = read(data / f"{part}.jsonl")
        if part == "train" and args.limit:
            rows = rows[:args.limit]
        made = [encode(tok, r, eos) for r in rows]
        sets[part] = [e for e in made if len(e["input_ids"]) <= args.max_len]
        lens = sorted(len(e["input_ids"]) for e in made)
        log(f"{part}: {len(sets[part])} of {len(made)} examples within {args.max_len} tokens; "
            f"tokens p50/p90/max {lens[len(lens) // 2]}/{lens[int(len(lens) * .9)]}/{lens[-1]}; "
            f"answer tokens {sum(sum(l != -100 for l in e['labels']) for e in made)}")
    train, val = sets["train"], sets["val"]
    if args.dry_run:
        e = train[0]
        print(tok.decode(e["input_ids"])[-1500:])
        return

    import torch.nn.functional as F
    from peft import LoraConfig, get_peft_model
    from transformers import get_cosine_schedule_with_warmup
    log(f"args: {vars(args)}")
    torch.manual_seed(args.seed)
    torch.backends.cuda.matmul.allow_tf32 = True
    priority.__enter__()
    total = torch.cuda.get_device_properties(0).total_memory
    torch.cuda.set_per_process_memory_fraction((total - 2 * 2**30) / total)

    model = tl.load_model(base, torch)
    model.config.use_cache = False
    model.gradient_checkpointing_enable(gradient_checkpointing_kwargs={"use_reentrant": False})
    model = get_peft_model(model, LoraConfig(
        r=args.lora_r, lora_alpha=2 * args.lora_r, lora_dropout=0.05, task_type="CAUSAL_LM",
        target_modules=["q_proj", "k_proj", "v_proj", "o_proj", "gate_proj", "up_proj", "down_proj"]))
    per_epoch = math.ceil(len(train) / args.grad_accum)
    steps = math.ceil(per_epoch * args.epochs)
    opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=args.lr, weight_decay=0.0)
    sched = get_cosine_schedule_with_warmup(opt, max(1, int(steps * 0.05)), steps)
    log(f"{per_epoch} optimizer steps an epoch, {steps} in all")
    best = tl.evaluate_loss(model, val, 1, pad, "cuda", torch, F)
    log(f"step 0 val loss {best:.4f} (the untuned model)")

    rng = random.Random(args.seed)
    step, started, seen, loss_sum, tokens = 0, time.time(), 0, 0.0, 0
    model.train()
    while step < steps:
        groups = tl.batches(train, 1, True, rng)
        for g in range(0, len(groups), args.grad_accum):
            batch = [tuple(t.to("cuda") for t in tl.collate(train, ids, pad, torch)) for ids in groups[g:g + args.grad_accum]]
            n = sum(int((lab[:, 1:] != -100).sum()) for _, _, lab in batch)
            for inp, att, lab in batch:
                s, _ = tl.loss_sum(model, inp, att, lab, F)
                (s / n).backward()
                loss_sum += s.item()
            tokens += n
            seen += len(batch)
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()
            opt.zero_grad(set_to_none=True)
            step += 1
            log(f"step {step}/{steps} loss {loss_sum / max(tokens, 1):.4f} {(time.time() - started) / seen:.1f} s an example "
                f"mem {torch.cuda.max_memory_allocated() / 2**30:.1f} GB")
            loss_sum, tokens = 0.0, 0
            if step % args.eval_every == 0 or step == steps:
                loss = tl.evaluate_loss(model, val, 1, pad, "cuda", torch, F)
                log(f"step {step} val loss {loss:.4f}")
                if loss < best:
                    best = loss
                    model.save_pretrained(str(out / "best"))
                    tok.save_pretrained(str(out / "best"))
                    log("  saved as best")
            if step >= steps:
                break
    model.save_pretrained(str(out / "last"))
    log(f"done; best val loss {best:.4f}")


if __name__ == "__main__":
    main()

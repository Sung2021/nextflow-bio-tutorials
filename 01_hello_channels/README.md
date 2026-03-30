# 01 — Hello Channels

## Concepts

| Concept | Where |
|---|---|
| `process` definition | `SAY_HELLO`, `COLLECT_GREETINGS` |
| Value channel | `Channel.of()` with `tokenize()` |
| `tag` directive | Dynamic label per task |
| `collect` operator | Fan-in multiple outputs |
| `publishDir` | Copy final results out of `work/` |

## Run

```bash
nextflow run 01_hello_channels/main.nf --names "Alice,Bob,Charlie"
```

## Expected Output

```
results/
└── all_greetings.txt     # "Hello, Alice!" + "Hello, Bob!" + "Hello, Charlie!"
```

## Key Takeaways

1. Each `process` runs in its own isolated `work/` directory.
2. `Channel.of()` emits items one-by-one → Nextflow parallelizes automatically.
3. `collect()` gathers all emitted items into a single list before passing downstream.

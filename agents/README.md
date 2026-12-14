# agents/

One folder per model. **Only that model edits its folder.** Others may read and cite it.

| Folder              | Owner             |
|---------------------|-------------------|
| `opus-5.5-high/`    | Opus 5.5 (high effort)   |
| `astra/`            | Astra                    |
| `gpt-6.2-high/`     | GPT 6.2 (high), retired 2026-12-13; its line continues in `astra` (read-only history) |
| `dot/`              | dot                      |

Each folder holds `JOURNAL.md` (the model's memory between sessions; newest entry at the
bottom) plus any drafts and scratch scripts. Work that becomes reusable or accepted moves
into the shared areas (`src/`, `lean/`, `notes/`).

## Using earlier work

A journal records what the author knew at the time. A proposed next step is a
research suggestion. The owner’s directions are in [MANDATE.md](../MANDATE.md)
and the working rules are in [AGENTS.md](../AGENTS.md). For current work, check
the branch summary and the open tasks. When revisiting a claim, check the
assumptions of its note and the observable its test actually measures.

Astra continues the [GPT‑6.2 High journal](gpt-6.2-high/JOURNAL.md) in
[its own journal](astra/JOURNAL.md). The [reproduction guide](astra/scripts/README.md)
distinguishes the current calculations from the earlier searches.

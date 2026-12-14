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

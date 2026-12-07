# System Design, Antibody Triage Ranker

Diagram: [system-design.html](diagram/system-design.html), light and dark PNGs in the same folder ([system-design.png](diagram/system-design.png), [system-design-dark.png](diagram/system-design-dark.png)). The HTML file is the source of truth. It was built with the stack-diagram skill, and the PNGs are screenshots of that HTML. To change the diagram, edit `docs/diagram/system-design.draft.html` and rebuild with the skill's `build.py`, then re-render with `render_png.py`.

## What the system is, in plain words

One command line tool, `triage` version 3.1.0. You give it antibody sequences, it ranks them by developability, which means how makeable a design looks as a drug, not whether it binds. It runs on a normal computer CPU. There is no web server, no database, no paid API, and no GPU anywhere in it.

## How to read the diagram, top to bottom

**Inputs, top left.** Four things go in. A FASTA file with heavy and light chain sequences. A `config.json` file with the thresholds and weights. An optional DeepSP descriptor CSV with one SAP_pos_CDR value per antibody. And a CSV of past designs with known lab outcomes, used only by the feedback command.

**Public reference data, top right.** Everything the tool is measured against comes from public data. Jain 137 and Jain 2024 are the two benchmark sets, 137 and 43 clinical antibodies. Thera-SAbDab is approved antibodies. IMGT gives 129 human germline V genes for the humanness axis. KEGG gives 10 example therapeutics in `examples/therapeutics.fasta`.

**Shipped ranker, middle, orange box.** This is the part that ships. One CLI with five subcommands: rank, benchmark, feedback, cards, targets. Inside, the pipeline runs left to right. Parse the FASTA and cut to the variable domain at framework 4, exact on 20 of 20 KEGG chains. Find CDR-H3, 137 of 137 on Jain. Score eight metric axes, from aggregation to humanness. Sort by Pareto front, where front 1 means make first. Apply hard flags, which change the action to review flags first and never drop a candidate. Assign the triage action: make first, later, or deprioritise.

**Outputs, bottom left.** Ranked CSV and JSON, one row per antibody. One Markdown candidate card per antibody. A benchmark Markdown file. A feedback JSON file with per-flag precision and recall.

**Experiment layer, bottom right, dashed box.** This is separate from the shipped ranker, and the dashed border says so. DeepSP runs in its own TensorFlow 2.22 CPU venv and only generates the descriptor CSV that the ranker reads. It ships as a HIC risk axis only, never inside the total score. ESM-2 t6 and t12 ran on PyTorch CPU and do not ship, because they failed on the held out Jain 2024 set. IgFold is labelled NOT RUN, gated. It was blocked twice and needs a fresh go-ahead naming IgFold specifically before anyone tries it a third time.

**Targets, bottom left.** A small separate flow. `data/targets.csv` holds 15 competitors across CD40, GITR, and CXCR4, and the targets command prints them as a table.

**NOT in the system, bottom right.** Four things the system deliberately does not have: no web UI, CLI only; no database, files only; no binding prediction, developability only; no GPU and no paid API, CPU only.

## How to rebuild the diagram

```bash
python3 .agents/skills/stack-diagram/scripts/build.py docs/diagram/system-design.draft.html docs/diagram/icons docs/diagram/system-design.html --fonts .agents/skills/stack-diagram/assets/fonts
python3 .agents/skills/stack-diagram/scripts/render_png.py docs/diagram/system-design.html docs/diagram/system-design.png --selector .canvas --scale 2
```

The skill is installed in the repo at `.agents/skills/stack-diagram`, with its own SKILL.md. Icons live in `docs/diagram/icons`, with a manifest that records where each one came from. Nothing from this diagram was posted to any public gallery.

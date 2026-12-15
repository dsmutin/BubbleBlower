# Toy example

Loads the MetaMetro bench `bubble_strain_2` (one two-taxon bubble), classifies it with bubbleblower and checks that the bubble is called a strain.

## Setup

```bash
conda env create -f ../../environment.yml
conda activate bubbleblower
cd examples/toy
```

## Run

```bash
python run.py
```

Expected: exit code 0 and JSON with `"status": "resolved"`, `"ok": true`, `"decision": "strain"`, `"n_bubbles": 1` and `"bench": "bubble_strain_2"`. The same JSON is written to `data/toy_result.json`. Exit code 1 means the decision was not `strain` or the bench did not have exactly one bubble.

# BubbleBlower

BubbleBlower compares reversible edits on coloured assembly graphs supplied by [MetaMetro](https://github.com/dsmutin/metaMetro). It reports the selected graph, edit history and structural diagnostics. The software is experimental.

## Installation

The supported installation uses the Conda environment from the [source repository](https://github.com/dsmutin/BubbleBlower). It installs the pinned MetaMetro checkout, PyTorch, PyTorch Geometric and the BubbleBlower command. Run the following in a checkout of the intended revision.

```sh
conda env create -f environment.yml
conda activate bubbleblower
python -m pip check
bubbleblower --version
bubbleblower
```

The wheel requires MetaMetro 0.42.0 from the pinned source checkout. A standalone package index installation is insufficient. The included model uses NumPy. The PyG classifier requires a matching PyG checkpoint.

See the [mode guide](https://github.com/dsmutin/BubbleBlower/blob/master/docs/modes.md), [graph contracts](https://github.com/dsmutin/BubbleBlower/blob/master/MANIFEST.md) and [evaluation limits](https://github.com/dsmutin/BubbleBlower/blob/master/docs/publication.md).

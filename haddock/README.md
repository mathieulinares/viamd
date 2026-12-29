# HADDOCK tutorials in VIAMD

Goal: reproduce the HADDOCK tutorials with VIAMD in place of ChimeraX and PyMOL,
keeping the original text next to the VIAMD version so each step can be checked.

## Layout

- `tutorials/<name>/original/` - the upstream tutorial text, unchanged.
- `tutorials/<name>/README.md` - the VIAMD walkthrough. Each step lists the original
  ChimeraX/PyMOL action, the VIAMD action, and the expected result.
- `data/` - tutorial input files. Git-ignored, because the files are large and
  distributed externally. Create it yourself (see below).

## Data

RNA Pol III tutorial (`RNA-Pol-III-2026`), from the SURF share linked in the
tutorial's Setup section (`https://surfdrive.surf.nl/s/BWxK2Ne8kJAzDjD`).
Unpack it so the layout is:

```
haddock/data/RNA-Pol-III-2026/cryo-EM/
haddock/data/RNA-Pol-III-2026/disvis/
```

A symlink to an existing copy works too. Do not commit the data.

## Licences and attribution

- Tutorial text: `haddocking/haddocking.github.io`, MIT licence.
- Tutorial data repository: `haddocking/RNA-Pol-III-2022`, Apache-2.0 licence.
- HADDOCK and the tutorials are by the Bonvin lab, Utrecht University.

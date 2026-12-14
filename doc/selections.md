# Selections

A selection is a set of atoms, described in plain English. Selections work in
the Command terminal, in the Assistant, and with the mouse, and every
selection command accepts either a name or a description:

```
select residues near the ligand
refine Ramachandran outliers in chain A
show the ligand as sticks
create selection called pocket with residues within 4 Å of the ligand
```

Type `help selections` in the Command terminal for a short version of this page.

## Contents

- [Naming atoms](#naming-atoms)
- [Residues and CIDs](#residues-and-cids)
- [Combining](#combining)
- [Nearby and containing](#nearby-and-containing)
- [Comparisons](#comparisons)
- [Validation](#validation)
- [The current selection and names](#the-current-selection-and-names)
- [The mouse](#the-mouse)
- [Tab completion](#tab-completion)
- [Commands](#commands)
- [Residue commands](#residue-commands)
- [Coming from PyMOL](#coming-from-pymol)
- [Things to watch for](#things-to-watch-for)

## Naming atoms

Words are case-insensitive. Each line lists the synonyms.

| Atoms | Words |
|---|---|
| everything / nothing | `everything` / `nothing` |
| a chain | `chain A`, `chains A and B`, `chain A, B` |
| residue numbers | `residue 45`, `residues 40 to 50`, `residues 40-50`, `residues 40, 42 and 45` |
| residue types | `histidines`, `glycine`, `HIS residues`, `residues named HIS and TYR`, or a residue name on its own (`HEM`, `HOH`) |
| atom names | `CA atoms`, `atoms named CA and CB` |
| elements | `sulfur atoms`, `zinc`, `oxygen`, `element S` |
| protein | `protein` |
| nucleic acid | `nucleic acid` |
| protein or nucleic acid | `polymer` |
| ligands | `ligands`, `the ligand` (every non-polymer, non-water residue that isn't an ion or a carbohydrate) |
| carbohydrates | `carbohydrates` (common sugar residues: NAG, MAN, BMA, FUC, GLC, GAL, SIA, XYP and the like) |
| waters | `waters` |
| ions | `ions` (single-atom non-water residues) |
| metals | `metals` (metal atoms outside protein and water: metal ions and the metals in clusters such as FES or SF4) |
| HETATM records | `hetatm` |
| hydrogens | `hydrogens` |
| main chain | `main chain` (N CA C O OXT HA, and the nucleic acid sugar-phosphate) |
| side chains | `side chains` (polymer atoms that aren't main chain) |
| secondary structure | `helices`, `strands`, `loops` (calculated when the model has none) |
| chain ends | `N-terminus`, `N-termini`, `C-terminus`, `C-termini` (first or last protein or nucleic acid residue of each chain) |
| alternate conformations | `alternate conformations` (whole residues with any alt conf atom) |
| the residue at the screen centre | `this residue` |
| what is on screen | `residues on screen` (needs the graphics window) |
| a model | `model 1`, `models 0 and 1` (the Coot molecule number) |
| the current selection | `the selection`, `the current selection` |
| a named selection | its name, e.g. `pocket` |

Element names: carbon, nitrogen, oxygen, sulfur (sulphur), phosphorus,
selenium, zinc, iron, magnesium, calcium, sodium, potassium, chlorine
(chloride), manganese, copper, nickel, cobalt, iodine, bromine, fluorine,
cadmium, mercury. Amino-acid names work singular or plural, e.g. `serine`, `serines`.

## Residues and CIDs

Residues can be written any of these ways:

| Written | Means |
|---|---|
| `A45`, `A/45` | residue 45 of chain A |
| `A 45`, `A 45 to 50` | the same, but only when it is the whole selection and the chain is a letter |
| `A/45/CB` | atom CB of A45 |
| `A40 to A50`, `A40 to 50`, `A/40-50` | a range in one chain |
| `//A/40-50/CA` | any mmdb CID, including atom lists (`//A/45/CA,CB`) and insertion codes (`//A/45.B`) |
| `/1/A/45` | a CID whose model field is the **Coot molecule number** (here molecule 1) |

Without a model number, a selection covers every loaded model.

## Combining

| Word | Effect | Example |
|---|---|---|
| `and` between things of the **same kind** | lists them: both are selected | `A45 and A50`, `chain A and chain B`, `HIS and TYR residues` |
| `and` between different kinds | narrows | `chain A and side chains` |
| no word at all | the same as `and` | `chain A side chains`, `histidines in chain B` |
| `or`, `,` | adds | `ligands or ions`, `A45, A50` |
| `except` | removes everything after it | `everything except waters and ions` |
| `not` | inverts the next thing | `not protein` |
| `( )` | groups | `chain A and (helices or ligands)` |

"Same kind" means two chains, two residue references, two residue types, two
elements, two atom names or two models.

Strongest first: nearby/containing words, then `not`, then `and` (and the
implied `and`), then `except`, then `or` and commas. So `not protein near
the ligand` is everything except the protein near the ligand.

Filler words are ignored: `the`, `an`, `that`, `which`, `is`, `are`. So
`residues that are near the ligand` works.

## Nearby and containing

| Phrase | Selects |
|---|---|
| `X near Y` | atoms of X within 5 Å of Y, **not counting Y itself** |
| `X within 4 Å of Y` | atoms of X within 4 Å of Y, **including Y** (`4 Å`, `4A`, `4 A`, `4 angstroms` or just `4`) |
| `X containing Y`, `X with Y` | X wherever it overlaps Y |
| `X in Y`, `X of Y`, `X from Y` | X narrowed to Y |

`in` and `from` qualify the start of the phrase, while `of` qualifies the nearest
thing. So `residues near A50 in model 0` means (residues near A50) in model 0,
and `residues near the side chains of A45` means residues near (A45's side
chains). Brackets give the other reading: `residues near (A50 in model 0)`.
At the end of a list, `in` and `from` cover the whole list: `A45 and A50 in
model 1` and `histidines and tyrosines in chain A` select both.

**Starting a phrase with `residues` or `chains` gives whole residues or
whole chains**:

```
residues near the ligand              whole residues with an atom within 5 Å of the ligand
atoms within 3 Å of A45/OG            just the atoms
waters within 3.5 Å of the ligands
chains containing HEM                 every chain with a haem in it
residues containing sulfur            Cys and Met (and anything else with S)
residues with B-factor above 60       whole residues with at least one such atom
side chains of residues 40 to 50
```

## Comparisons

For `B-factor` (also written `B factor`) and `occupancy`:

| Written | Means |
|---|---|
| `above 60`, `> 60` | more than 60 |
| `below 60`, `< 60` | less than 60 |
| `at least 60`, `>= 60` / `at most 60`, `<= 60` | inclusive |
| `between 20 and 40` | 20 to 40 inclusive |
| `= 1`, `!= 1` | equal / not equal |

## Validation

These whole-residue selections come from Coot's own validation and combine with
everything else (`refine Ramachandran outliers near the ligand`).

| Phrase | Selects |
|---|---|
| `Ramachandran outliers` | residues whose Ramachandran probability is below 0.02 |
| `rotamer outliers` | side chains below the outlier band for their type: 20% (Val Thr Ser Cys Pro), 10% (Phe Tyr Asp Asn His Trp), 5% (Glu Gln Met Ile Leu and others), 2.5% (Lys Arg) |
| `clashes` | residues in a non-H-bond atom overlap larger than 1 Å³ |
| `poorly fitting residues` | residues whose mean density at their atoms is below 1.5 × the map rmsd (needs a refinement map) |
| `residues with missing atoms` | residues missing atoms from their dictionary |

## The current selection and names

- `select …` replaces the **current selection** and highlights it with pink halos.
- `create selection called pocket with …` stores a **named selection** and makes
  it current. Names can then be used anywhere, including inside other
  descriptions (`pocket and side chains`).
- `the selection` always means the current one.
- Selections are fixed at the moment they are made: `residues near the ligand`
  doesn't follow the ligand if it moves.
- When atoms are deleted they leave every selection. When a model is closed, its
  atoms leave every selection, and a selection with nothing left is forgotten.
- A name can't be a keyword, an element or amino-acid name, or look like a
  residue (`A45`, `s1`).

## The mouse

| Action | Effect |
|---|---|
| Ctrl-click | add or remove the residue under the pointer in the current selection |
| Ctrl-Shift-drag | draw a box and add everything inside it |
| Escape | clear the highlighted selection (named selections are kept) |

`set selection mode atoms`, `residues` or `chains` changes what a click picks.
`name this selection pocket` keeps what you picked.

## Tab completion

Tab completes a selection wherever a command takes one, one phrase at a time:

| Typed | Tab offers |
|---|---|
| `select ` | common starting words, the ligands in the loaded models, and your named selections |
| `select ram` | `Ramachandran outliers` |
| `select chain ` | the chain IDs in the loaded models |
| `select residues ` | `near`, `within`, `containing`, `named`, `in`, `of` |
| `select residues within 4 ` | `Å`, `of` |
| `select B-factor ` | `above`, `below`, `between`, `at least`, `at most` |
| `select residues named ` | the residue names in the loaded models |
| `add waters to ` | your named selections and `the selection` |
| `show the ligand as ` | `sticks`, `ball-and-stick`, `ribbon`, `surface` |

Amino-acid and element names (`histidines`, `zinc`) appear as soon as you type their first letter.

Tab after `go to blob `, `go to peak ` or `go to clash ` lists the blobs, peaks or clashes
found by the last `find blobs`, `find difference map peaks` or `check clashes`, with their size
and position. `next one` and `previous one` step through whatever list was shown last.

The options are coloured by what they are: command words in the normal text colour, selection
words in green, things in your models (chain IDs, residue names, model and map numbers) in
blue, your named selections in purple, and colour names in their own colour.

A command that stops just before a value says what it needs: `refine chain` answers that
`chain` on its own would be everything, and `go to blob` asks for a number from 1 to the
number of blobs found (or tells you to run `find blobs` first).

## Commands

| Command | Example |
|---|---|
| select | `select residues near the ligand` |
| create a named selection | `create selection called pocket with residues near the ligand` |
| name the current selection | `name this selection pocket` |
| add / remove | `add A60 to pocket`, `remove hydrogens from the selection` |
| grow | `grow pocket by 3 Å` (adds whole residues within 3 Å) |
| invert | `invert the selection` |
| describe | `describe the selection`, `describe pocket`, `describe waters near the ligand` |
| list | `list selections` |
| forget | `deselect pocket`, `deselect` (the current selection), `clear selections` |
| go to | `go to the selection`, `go to pocket`, `go to residues near A50` (centres and zooms out until all of it is on screen) |
| colour | `colour pocket red` |
| draw | `show the ligand as sticks`, `show chain A as ribbon`, `show pocket as a surface` |
| hide / show atoms | `hide waters`, `show hydrogens` |
| refine / regularize | `refine the selection`, `regularize pocket` |
| delete atoms | `delete waters within 2 Å of the ligand` (undo restores them) |
| copy | `copy pocket to a new model` |
| save | `save pocket as pocket.pdb` (`.cif` writes mmCIF; one model at a time) |

## Residue commands

Every command that works on residues takes a selection. With nothing named it acts
on the active residue, the one at the centre of the screen.

| Command | Example |
|---|---|
| refine | `refine`, `refine A45`, `refine A40 to A50`, `refine rotamer outliers near the ligand` |
| regularise | `regularise A45`, `regularise pocket` |
| refine sphere | `refine sphere`, `refine sphere around A89` (Coot's sphere refine; around several residues, every residue within 5 Å of them) |
| fix rotamer | `fix rotamer A45`, `fix rotamers of rotamer outliers in chain A` |
| autofit, backrub | `autofit A72`, `autofit rotamer outliers in chain A`, `backrub A89` |
| pepflip | `pepflip A41` |
| replace | `replace A41 with ALA`, `replace residues 60 to 61 in chain A with GLY` |
| add | `add altconf to A20`, `add OXT to C-termini`, `add terminal residue to A93 as ALA` |
| score | `score A45`, `score residues near the ligand` |
| check | `check rotamers in chain A`, `check clashes near the ligand`, `check everything in model 1` (with nothing named, the whole active model) |
| refine B-factors | `refine b-factors`, `refine b-factors of A40 to A50`, `refine b-factors of model 0` (the method refines the whole model; only the selected residues keep their new B-factors) |
| go to | `go to A45` (makes it the active residue), `go to A/45/CB`, `go to chain A` |
| show environment | `show environment of A89` (one residue) |
| delete | `delete A93`, `delete residue A93` |

Refining one residue or one unbroken stretch (`A40 to A50`, `chain A`) refines it as a
zone. Anything else (`A40 and A50`, `residues near the ligand`) is refined as one set of
residues. Fitting tools such as autofit, pepflip and fix rotamer run on each residue in turn.

A command that would change more than 50 residues stops and asks first: add `confirm`
to the end (`regularise chain A confirm`) to go ahead. `residues`, `atoms` or `chains`
on their own are an error rather than everything; write `everything` if you mean it.

## Coming from PyMOL

Each thing has one English name. PyMOL shorthand and other synonyms (`backbone`,
`solvent`, `close to`, `over 60` …) are built in but switched off for now, so
one phrase means one thing. To translate:

| PyMOL | Coot |
|---|---|
| `resi 40-50`, `resi 40+42` | `residues 40 to 50`, `residues 40 and 42` |
| `resn HIS+TYR` | `HIS and TYR residues` |
| `name CA` | `CA atoms` |
| `elem S` | `sulfur atoms` |
| `chain A+B` | `chains A and B` |
| `b > 60`, `q < 1` | `B-factor above 60`, `occupancy below 1` |
| `byres ligand around 5` | `residues near the ligand` |
| `ligand expand 5` | `ligand or atoms within 5 Å of ligand` |
| `bychain resn HEM` | `chains containing HEM` |
| `sc.`, `bb.`, `h.`, `sol.`, `org.` | `side chains`, `main chain`, `hydrogens`, `waters`, `ligands` |
| `chain A and chain B` (selects nothing) | `chain A and chain B` (selects both) |
| `select site, …` | `create selection called site with …` |

## Things to watch for

- After `chain`, short words joined by `and` or commas are read as more chain
  IDs: `chain A and B` is two chains, and `chain A and b > 50` reads `b` as
  chain B. Write `B-factor` in full.
- A typo between two words Coot knows doesn't raise an error. It just narrows the
  selection (the missing word is read as an implied `and`). An unknown word
  is an error that names it.
- `near` excludes the thing you're near; `within … of` includes it.
- A bare 3-letter word is read as a residue name only when it is a standard
  residue or appears in a loaded model; otherwise it must be a selection name.

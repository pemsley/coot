# Coot command reference

The commands below are typed into the **Command** tab of the Python/AI
terminal. They exist so that the things you do most often while building a
model are a short phrase rather than a hunt through the menus or a remembered
API call: `refine chain A`, `fetch 4hhb`, `colour map 1 blue`, `go to A/89`.

The guiding idea is that you should be able to type roughly what you mean.
Each command is a pattern rather than a fixed string, so the obvious synonyms
and phrasings reach the same place - `show`/`display`, `hide`/`undisplay`,
`centre on`/`go to` - and both British and American spellings of "colour" are
accepted. Matching ignores case and collapses runs of whitespace, and dictated
input is normalised first, so "model zero" spoken into the field works exactly
like "model 0" typed.

Arguments follow the same principle. Where a command takes a model or map
number, omitting it acts on the *active* molecule, which is usually the one
you mean; where it takes a residue you can name it (`A/89`) or leave it out
and act on the residue at the centre of the screen. Tab completion fills in
what it can and offers the live candidates - the molecules actually loaded,
the colours actually available, the files actually on disk.

Every command is a small Python function that carries its own help text,
examples, category and notes alongside it (see
`python/coot_commands/registry.py`). That metadata is the single source of
truth: the in-app `help` command and this reference are both generated from
it, so neither can drift from what the code really accepts. Adding a command
means writing the function and filling in the decorator; the documentation
follows for free.

> This file is generated from the command definitions (`python/coot_commands/`). Do not edit by hand - run `python3 -m coot_commands.docs` to regenerate.

## Contents

- [Look](#look) - 35 commands
- [Rendering](#rendering) - 20 commands
- [Go to](#go-to) - 9 commands
- [Select](#select) - 11 commands
- [Build & edit](#build--edit) - 13 commands
- [Refine](#refine) - 4 commands
- [Check](#check) - 15 commands
- [Maps](#maps) - 6 commands
- [Files & models](#files--models) - 19 commands
- [Settings](#settings) - 20 commands
- [Help](#help) - 4 commands

## Look

### `clear labels`

Remove all atom labels.

Examples:

- `clear labels`
- `clear all labels`

### `close sequence`

Close the sequence view for a model.

Examples:

- `close sequence`
- `close sequence of model 0`

Closes the sequence view opened by 'open sequence'. With no model number, acts on the active model.

### `colour pocket red`

Colour the atoms of a selection.

Examples:

- `colour pocket red`
- `colour chain B side chains orange`

Switches the model to user-defined colours. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `coloured carbons`

Use element-coloured carbons for a model.

Examples:

- `coloured carbons`
- `coloured carbons for model 0`

Uses per-element carbon colouring. With no model number, acts on the active model.

### `show only active`

Show only the active model, hiding the others.

Hides every model except the active one.

### `grey carbons`

Use grey carbon colours for a model.

Examples:

- `grey carbons`
- `grey carbons for model 0`

Uses grey for carbon atoms. With no model number, acts on the active model.

### `hide unit cell`

Hide the unit cell of a model.

Examples:

- `hide unit cell`
- `hide unit cell 0`

Hides the unit cell box for the model. With no model number, acts on the active model.

### `hide contact dots`

Hide the contact dots.

Hides the contact dots, as the Atom Overlaps toolbar toggle does.

### `hide residue environment`

Hide the residue environment distances.

Examples:

- `hide residue environment`
- `hide environment`

Hides the residue environment distances.

### `hide map 1`

Hide (undisplay) a map.

Examples:

- `hide map 1`
- `hide map`

With no map number, acts on the active map.

### `hide maps`

Hide (undisplay) several maps.

Examples:

- `hide maps`
- `hide maps 1 and 3`

Hides every map, or the ones listed.

### `hide model 0`

Hide (undisplay) a model.

Examples:

- `hide model 0`
- `hide model`

With no model number, acts on the active model.

### `hide models`

Hide (undisplay) several models.

Examples:

- `hide models`
- `hide models 0 and 2`

Hides every model, or the ones listed.

### `hide ribbons`

Hide the ribbon representation of a model.

Examples:

- `hide ribbons`
- `hide ribbons for model 0`

Removes the ribbon representation added by 'show ribbons'. With no model number, acts on the active model.

### `hide waters`

Hide the atoms of a selection.

Examples:

- `hide waters`
- `hide hydrogens in chain A`

Stops drawing the selected atoms; 'show' with the same selection brings back every hidden atom of those models. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `hide surface`

Hide the molecular surface of a model.

Examples:

- `hide surface`
- `hide surface for model 0`

Removes the molecular surface added by 'show surface'. With no model number, acts on the active model.

### `hide symmetry`

Hide symmetry-related molecules.

### `open sequence`

Open the sequence view for a model.

Examples:

- `open sequence`
- `open sequence of model 0`

Opens the sequence view for the model. Close it again with 'close sequence'. With no model number, acts on the active model.

### `rock`

Toggle rocking the view.

Toggles idle rocking; issue again to stop.

### `autozoom on`

Turn automatic view-following on or off.

Examples:

- `autozoom on`
- `autozoom off`

When on (the default), the view follows whatever a command acts on: centring on the residue and picking a zoom that fits it, so you can see the assistant work. Turn it off to keep the view where you put it; the explicit 'zoom to ...' commands still work either way.

### `orthographic`

Switch between orthographic and perspective projection.

Examples:

- `orthographic`
- `perspective view`

### `zoom to 30`

Set the view zoom factor.

Examples:

- `zoom to 30`
- `set zoom 50`

Larger numbers zoom out. Typical range ~10-100.

### `show unit cell`

Show the unit cell of a model.

Examples:

- `show unit cell`
- `show unit cell 0`

Shows the crystallographic unit cell box for the model. With no model number, acts on the active model.

### `show contact dots`

Show all-atom contact dots for a model.

Examples:

- `show contact dots`
- `show contact dots for model 0`

Draws all-atom contact dots (clashes and close contacts) for the whole model, as Validate > Atom Overlaps does. With no model number, acts on the active model.

### `show environment`

Show the environment distances around a residue.

Examples:

- `show environment`
- `show environment of A89`

Shows the environment distances (contacts and H-bonds) around one residue, centring on it. With none named, uses the active residue (the one at the centre of the screen).

### `show map 1`

Show (display) a map.

Examples:

- `show map 1`
- `show map`

With no map number, acts on the active map.

### `show maps`

Show (display) several maps.

Examples:

- `show maps`
- `show maps 1 and 3`

Shows every map, or the ones listed.

### `show model 0`

Show (display) a model.

Examples:

- `show model 0`
- `show model`

With no model number, acts on the active model.

### `show models`

Show (display) several models.

Examples:

- `show models`
- `show models 0 and 2`

Shows every model, or the ones listed.

### `show ribbons`

Show a ribbon representation of a model.

Examples:

- `show ribbons`
- `show ribbons for model 0`

Draws a ribbon (cartoon) representation of the whole model, coloured by chain. With no model number, acts on the active model.

### `show hydrogens`

Show hidden atoms again.

Draws again every hidden atom of the models in the selection. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `show surface`

Show a molecular surface of a model.

Examples:

- `show surface`
- `show surface for model 0`

Draws a molecular surface for the whole model, coloured by chain. With no model number, acts on the active model.

### `show symmetry`

Show symmetry-related molecules.

### `spin`

Toggle spinning the view.

Toggles idle spinning; issue again to stop.

### `fullscreen`

Toggle fullscreen mode.

Toggles fullscreen; issue again to leave fullscreen.


## Rendering

### `set ambient occlusion on`

Turn screen-space ambient occlusion on or off.

Examples:

- `set ambient occlusion on`
- `ambient occlusion off`

Screen-space ambient occlusion: darkens crevices and contact regions, giving strong shape and depth. One of the biggest wins for a figure.

### `set ambient occlusion bias to 0.05`

Set the ambient-occlusion (SSAO) bias.

Bias that suppresses self-occlusion speckling; small values (~0.02-0.1). Raise it if flat surfaces look noisy.

### `set ambient occlusion blur to 2`

Set the ambient-occlusion blur size.

Blur kernel size applied to the SSAO buffer to hide sampling noise (typical 1-4).

### `set ambient occlusion radius to 0.5`

Set the ambient-occlusion (SSAO) sampling radius.

Examples:

- `set ambient occlusion radius to 0.5`
- `set ambient occlusion radius 1.0`

The radius (in world units) over which ambient occlusion is sampled. Larger radii shade broader hollows.

### `set ambient occlusion samples to 64`

Set the number of ambient-occlusion kernel samples.

Number of SSAO kernel samples: higher is smoother but slower (typical 32-64).

### `set ambient occlusion strength to 0.6`

Set the ambient-occlusion (SSAO) strength.

Examples:

- `set ambient occlusion strength to 0.6`
- `set ambient occlusion strength 0.8`

How dark the ambient-occlusion shading gets. ~0.4-0.9 reads well; above ~1.2 looks sooty.

### `set background to black`

Set the background colour, by name or RGB triple.

Examples:

- `set background to black`
- `background black`
- `set background white`
- `set background colour to 0.1 0.1 0.15`

Background colour, by name (e.g. black, white, sky) or as three 0-1 RGB values. Black or near-black makes bright models pop; white suits print figures.

### `set bond smoothness to 3`

Set the bond/atom mesh smoothness factor.

Number of sides on the bond cylinders / atom spheres: higher is rounder and smoother (typical 1-4). Raise it for a close-up figure.

### `set brightness to 1.1`

Set the post-processing brightness.

Overall image brightness multiplier of the post-process pass (1.0 = unchanged).

### `set depth of field on`

Turn depth-of-field (focus) blur on or off.

Examples:

- `set depth of field on`
- `depth of field off`

Depth-of-field blur: keeps the focal plane sharp and blurs foreground/background, drawing the eye to the subject.

### `set depth of field distance to 0.5`

Set the depth-of-field focal-plane depth.

Where the focal plane sits in depth (0 = near, 1 = far). Put it on the subject you want sharp.

### `set depth of field strength to 1.0`

Set the depth-of-field blur strength.

How strongly out-of-focus regions are blurred.

### `set fancy lighting on`

Enable or disable the fancy (per-fragment) lighting shader.

Examples:

- `set fancy lighting on`
- `fancy lighting off`

Turns on Coot's modern per-fragment lighting shader. Most of the other appearance controls (shadows, ambient occlusion, specular highlights) only take visible effect with fancy lighting on.

### `set fog on`

Turn depth-cueing fog on or off.

Examples:

- `set fog on`
- `fog off`

Depth-cueing fog: fades distant atoms into the background so the eye reads depth. Good for thick views; can wash out a thin one.

### `set gamma to 1.0`

Set the post-processing gamma.

Gamma of the post-process pass (1.0 = unchanged; >1 lifts midtones, <1 deepens them).

### `set model specular to 0.5 128`

Set a model's specular strength and (optionally) shininess.

Examples:

- `set model specular to 0.5 128`
- `set specular for model 0 to 0.3`

Specular highlight of a model's atoms: STRENGTH (~0-1, how bright the highlight) and optional SHININESS (~8-256, how tight it is). Higher shininess gives a smaller, glossier highlight. With no model number, acts on the active model.

### `set outline on`

Turn the silhouette outline effect on or off.

Examples:

- `set outline on`
- `outline off`

Draws a dark silhouette outline around objects, for a molecular-illustration / cartoon look.

### `set shadow resolution to 2`

Set the shadow-map resolution multiplier.

Shadow-map resolution multiplier: higher gives crisper shadows at a memory/speed cost (typical 1-4).

### `set shadow softness to 2`

Set the shadow-edge softness.

Softness of shadow edges (typical 1-3): higher is softer, more diffuse shadows.

### `set shadow strength to 0.5`

Set the cast-shadow strength.

How dark cast shadows are (0 = none, ~0.4-0.7 is a natural figure look, 1 = very dark).


## Go to

### `centre at 12.0 4.5 -3.2`

Centre the view on an x, y, z position.

Centres the view on the given orthogonal coordinates.

### `go to blob 1`

Centre the view on a blob from the last 'find blobs' result.

Centres the view on one of the blobs from the most recent 'find blobs', numbered from 1 (largest first).

### `go to clash 1`

Centre and zoom on one clash from the last clash search.

Frames one of the clashes found by the most recent 'check clashes' OR 'check everything', numbered from 1 (largest first). Unlike going to a residue, this fits BOTH clashing residues in the view - a clash is a relationship between two things and you cannot judge it while one of them is off screen. Either command populates the list, so there is no need to re-run the clash search.

### `go to peak 1`

Centre the view on a peak from the last difference map peak search.

Centres the view on one of the peaks from the most recent 'find difference map peaks', numbered from 1 (strongest first).

### `next one`

Go to the next item of the last list.

Examples:

- `next one`
- `go to next outlier`

Steps forward through the list the last check or search showed - outliers, clashes, blobs or peaks - centring on each in turn.

### `next residue`

Centre on the next residue.

Examples:

- `next residue`
- `next`

Centres on the next residue after the active one (like the space bar). The active residue is the one at the centre of the screen.

### `previous one`

Go to the previous item of the last list.

Steps back through the list the last check or search showed.

### `previous residue`

Centre on the previous residue.

Examples:

- `previous residue`
- `previous`

Centres on the residue before the active one (like shift-space). The active residue is the one at the centre of the screen.

### `go to pocket`

Centre on a selection and zoom out until all of it is on screen.

Examples:

- `go to pocket`
- `go to the selection`
- `go to residues near the ligand`

A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).


## Select

### `add A50 to the selection`

Add atoms to a selection.

Examples:

- `add A50 to the selection`
- `add waters near the ligand to pocket`

With 'the selection', adds to the current selection. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `clear selections`

Forget every named selection.

### `create selection called site with residues near the ligand`

Create a named selection.

Examples:

- `create selection called site with residues near the ligand`
- `create a selection called pocket from A40 to A50 and the ligand`

Stores the atoms under the name, makes it the current selection and highlights it. The name can then be used wherever a selection is accepted. Things: everything, chain A, chains A and B, residues 40 to 50, A40 to A50, A45, histidines, HIS residues, CA atoms, sulfur atoms, protein, nucleic acid, ligands, carbohydrates, waters, ions, metals, hydrogens, main chain, side chains, helices, strands, loops, N-terminus, C-terminus, alternate conformations, this residue, residues on screen, Ramachandran outliers, rotamer outliers, clashes, poorly fitting residues, missing atoms, B-factor above 60, occupancy below 1, model 1. Joining: 'and' between things of the same kind lists them (A45 and A50 is both residues), otherwise it narrows (chain A and side chains); 'or' and commas add; 'except' removes; brackets group. Nearby: 'residues near X' (within 5 Å, X excluded), 'residues within 4 Å of X', 'chains containing HEM', 'side chains of residues 40 to 50'. Starting with 'residues' or 'chains' gives whole residues or chains. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `describe the selection`

Describe what a selection contains.

Examples:

- `describe the selection`
- `describe pocket`
- `describe waters near the ligand`

Lists what a selection contains - protein and nucleic acid as residue ranges, carbohydrates, ligands and ions by name, waters as a count - without changing anything. 'describe the selection' describes the current selection. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `deselect site`

Forget a named selection.

Examples:

- `deselect site`
- `deselect`

With no name, forgets the current selection. The atoms are not changed.

### `grow the selection by 3 Å`

Grow a selection by whole residues within a distance.

Examples:

- `grow the selection by 3 Å`
- `grow pocket by 2`

Adds every residue with an atom within the distance of the selection.

### `invert the selection`

Select everything that isn't selected, and nothing that is.

Examples:

- `invert the selection`
- `invert pocket`

### `list selections`

List the named selections.

### `name this selection pocket`

Give the current selection a name.

Keeps the current selection (for example one made with 'select') under a name.

### `remove A50 from the selection`

Remove atoms from a selection.

Examples:

- `remove A50 from the selection`
- `remove hydrogens from pocket`

Only changes the selection; the atoms stay in the model. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `select residues near the ligand`

Select atoms and highlight them.

Examples:

- `select residues near the ligand`
- `select chain A side chains`
- `select Ramachandran outliers in chain B`

Replaces the current unnamed selection (sele) and highlights it. Use 'create selection called NAME with ...' to keep a selection under a name. Things: everything, chain A, chains A and B, residues 40 to 50, A40 to A50, A45, histidines, HIS residues, CA atoms, sulfur atoms, protein, nucleic acid, ligands, carbohydrates, waters, ions, metals, hydrogens, main chain, side chains, helices, strands, loops, N-terminus, C-terminus, alternate conformations, this residue, residues on screen, Ramachandran outliers, rotamer outliers, clashes, poorly fitting residues, missing atoms, B-factor above 60, occupancy below 1, model 1. Joining: 'and' between things of the same kind lists them (A45 and A50 is both residues), otherwise it narrows (chain A and side chains); 'or' and commas add; 'except' removes; brackets group. Nearby: 'residues near X' (within 5 Å, X excluded), 'residues within 4 Å of X', 'chains containing HEM', 'side chains of residues 40 to 50'. Starting with 'residues' or 'chains' gives whole residues or chains. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).


## Build & edit

### `add altconf A72`

Add alternate conformations to residues.

Examples:

- `add altconf A72`
- `add altconf`

Adds an alternate conformer to every residue of the selection. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `add monomer SO4 here`

Add a monomer (by 3-letter code) at the screen centre.

Examples:

- `add monomer SO4 here`
- `add monomer GOL`

Fetches the named monomer from the dictionary and moves it to the screen centre. Use "add water" for a single water atom, and "fit ligand" to search for it in the density instead.

### `add OXT to A89`

Add terminal OXT atoms to residues.

Examples:

- `add OXT to A89`
- `add OXT to C-termini`
- `add OXT`

Adds a terminal OXT oxygen to every residue of the selection (usually chain C-termini). Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `add terminal residue to A89`

Add a terminal residue onto the end of a chain.

Examples:

- `add terminal residue to A89`
- `add terminal residue`
- `add terminal residue to A89 as ALA`

Builds a new residue onto the end of a chain, attached to each terminal residue of the selection and fitted against the refinement map. The type defaults to 'auto' (guessed from any sequence); add 'as ALA' to force one. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `add water here`

Add a water at the screen centre.

Examples:

- `add water here`
- `add water`

Places a water atom at the screen centre (the pointer position), like the 'Place Atom At Pointer' tool.

### `autofit A72`

Auto-fit the best rotamer for residues.

Examples:

- `autofit A72`
- `autofit rotamer outliers in chain A`
- `autofit`

Auto-fits the best rotamer for every residue of the selection against the refinement map (open a map first). Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `backrub A89`

Apply a backrub rotamer fit to residues.

Examples:

- `backrub A89`
- `backrub`

Applies a backrub rotamer fit to every residue of the selection. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `delete pocket`

Delete the atoms of a selection from the model.

Examples:

- `delete pocket`
- `delete waters within 2 Å of the ligand`

Deletes the selected atoms from the model (undo brings them back); whole residues are deleted as residues. Use 'deselect' to forget a selection instead. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `fit ligand LIG`

Fit a ligand into density by its three-letter code.

Examples:

- `fit ligand LIG`
- `fit ligand ATP here`
- `fit ligand NAG into model 0 map 1`

Fits a ligand (by three-letter code) into density, the same as Ligand > Find Ligands. Uses the active model and the refinement map by default. Add 'here' to search only at the current view centre - handy after 'go to blob N'. Returns the molecule numbers of the fitted solutions. To place a monomer at the screen centre without searching, use 'add ligand'.

### `fix rotamer A45`

Auto-fit then backrub side chains, keeping whichever scores best.

Examples:

- `fix rotamer A45`
- `fix rotamers of rotamer outliers near the ligand`
- `fix rotamer`

Tries the standard rotamer repair sequence and keeps whichever result is best: score the residue, auto-fit the best rotamer, score again, then apply a backrub and score once more. The conformation with the best score is kept and the others are reverted, so this never leaves the residue worse than it started. 'Best' means: out of rotamer-outlier territory first, then the highest density fit. Needs a refinement map. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `pepflip A89`

Flip the peptides following residues.

Examples:

- `pepflip A89`
- `pepflip`

Flips the peptide bond following every residue of the selection by 180. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `replace A72 with ALA`

Mutate residues to another type and auto-fit them.

Examples:

- `replace A72 with ALA`
- `replace residues 40 to 45 in chain A with GLY`
- `replace with ALA`

Mutates every residue of the selection to the given (1- or 3-letter) type and, when a refinement map is set, auto-fits the new side chain, as the Mutate menu does. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `undo`

Undo the last action.

Undoes the last modification.


## Refine

### `refine b-factors`

Refine the atomic B-factors (ADPs) of a selection's residues.

Examples:

- `refine b-factors`
- `refine b-factors of A40 to A50`
- `refine b-factors of model 0`

Refines atomic B-factors (ADPs) by the shiftfield method against the reflection data, so the refinement map must come from reflection data. The method works on the whole model; only the selected residues keep their new B-factors and every other atom gets its old one back. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen).

### `refine A45`

Real-space refine a selection's residues.

Examples:

- `refine A45`
- `refine A40 to A50`
- `refine chain A`
- `refine rotamer outliers near the ligand`
- `refine`

Real-space refines the residues of a selection against the refinement map. One residue or one unbroken stretch is refined as a zone; anything else is refined as a set of residues together. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `refine sphere`

Real-space refine the sphere of residues around a selection.

Examples:

- `refine sphere`
- `refine sphere around A89`
- `refine sphere around pocket`

Real-space refines a residue together with everything close to it in space (Coot's sphere refine). Around several residues, refines every residue within 4.3 A of them. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.

### `regularise A45`

Regularise a selection's residues.

Examples:

- `regularise A45`
- `regularise pocket`
- `regularise`

Regularises the residues of a selection (geometry only, no map). Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen). More than 50 residues at once asks you to add 'confirm' to the end of the command first.


## Check

### `check c-beta deviations`

List C-beta deviations.

Examples:

- `check c-beta deviations`
- `check c-beta deviations in chain A`
- `check c-beta deviations near the ligand`

Lists residues whose C-beta is more than 0.25 Å from where the backbone puts it - a sign of a strained or misbuilt residue. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check chiral volumes`

List chiral volume errors.

Examples:

- `check chiral volumes`
- `check chiral volumes in chain A`
- `check chiral volumes near the ligand`

Lists chiral centres with the wrong handedness. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check cis peptides`

List cis peptide bonds.

Examples:

- `check cis peptides`
- `check cis peptides in chain A`
- `check cis peptides near the ligand`

Lists cis peptide bonds. Cis peptides before proline are common and usually fine; other cis peptides are worth checking. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check clashes`

List steric clashes (atom overlaps).

Examples:

- `check clashes`
- `check clashes in chain A`
- `check clashes near the ligand`

Lists atom overlaps (steric clashes) of 1.2 Å³ or more, not counting H-bonds - the same rule as the 'clashes' selection - naming both atoms of each pair. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check missing atoms`

List residues with missing atoms.

Examples:

- `check missing atoms`
- `check missing atoms in chain A`
- `check missing atoms near the ligand`

Lists residues that are missing atoms from their dictionary. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check everything`

Run every model check and list the worst problems of each kind.

Examples:

- `check everything`
- `check model 1`
- `check everything in chain A`

Runs every model check at once - Ramachandran, rotamers, clashes, C-beta deviations, chiral volumes and missing atoms - and lists the worst few of each. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check non-standard residues`

List non-standard residues.

Examples:

- `check non-standard residues`
- `check non-standard residues in chain A`
- `check non-standard residues near the ligand`

Lists residues that are not standard amino acids or water - ligands, ions, modified residues and the like. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check ramachandran`

List Ramachandran outliers.

Examples:

- `check ramachandran`
- `check ramachandran in chain A`
- `check ramachandran near the ligand`

Lists residues in improbable regions of the Ramachandran plot (below 0.3% likely). Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check rotamers`

List rotamer outliers.

Examples:

- `check rotamers`
- `check rotamers in chain A`
- `check rotamers near the ligand`

Lists side chains whose rotamer is below 1% likely - the same rule as Validate > Validation Outliers and the 'rotamer outliers' selection. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `check waters`

List highly coordinated waters (possible ions).

Examples:

- `check waters`
- `check waters in chain A`
- `check waters near the ligand`

Lists waters with 5 or more contacts within 2.7 Å, which may be misassigned ions. Takes any selection (chain A, model 1, residues near the ligand); with none, the whole active model.

### `find blobs`

List unmodelled density blobs (candidate build sites).

Examples:

- `find blobs`
- `find unmodelled blobs`
- `find blobs above 3 sigma`
- `find blobs in map 2 above 3 sigma`
- `find blobs above 3 sigma in map 2`

Lists peaks of density not accounted for by the model - candidate sites for waters, ligands or unbuilt residues - largest first, each with the residue it sits next to. The search masks out density within 1.9 Å of the model and finds the peaks left over. Defaults match Coot's Find Blobs dialog: the first loaded map, at Coot's find-waters cut-off (1.4 sigma unless changed). Name another map with 'in map N' (e.g. the difference map) or a threshold with 'above 3 sigma'.

### `find difference map peaks`

List positive and negative difference map peaks.

Examples:

- `find difference map peaks`
- `find difference map peaks above 3 sigma`

Lists peaks in the Fo-Fc difference map, strongest first, each with the residue it sits next to. Positive peaks are density the model is missing (atoms, waters, ligands); negative peaks are model where there is no density. Uses the first difference map at 5.6 sigma unless told otherwise. With no model number, acts on the active model.

### `open gln and asn outliers`

Open the Gln/Asn side-chain flip (B-factor outlier) panel.

Opens Coot's Gln/Asn B-factor outlier panel, which flags glutamine and asparagine side chains that may need a 180 degree flip, with a button to flip each. With no model number, acts on the active model.

### `open validation`

Open the interactive validation overlay for a model.

Examples:

- `open validation`
- `open validation overlay`

Opens Coot's interactive validation overlay (Ramachandran, rotamers, density fit and more) for a model against the active map. With no model number, acts on the active model. With no map number, acts on the active map.

### `score A45`

Report the rotamer, density fit and clashes of residues.

Examples:

- `score A45`
- `score residues near the ligand`
- `score residue`

Reports how good one residue looks right now: its rotamer probability (with the outlier threshold), its density fit against the refinement map, and its clash volume. Use it before and after a fit to see whether the fit helped. Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the ligand); with none, the active residue (the one at the centre of the screen).


## Maps

### `colour map 1 blue`

Set a map's colour.

Examples:

- `colour map 1 blue`
- `colour map cyan`

With no map number, acts on the active map.

### `contour map 1 to 0.35`

Set a map's absolute contour level.

Examples:

- `contour map 1 to 0.35`
- `contour to 0.3`

Sets the absolute contour level (map units). With no map number, acts on the active map. Add "sigma" to contour in RMSD units instead.

### `contour map 1 to 1.5 sigma`

Set a map's contour level in sigma.

Examples:

- `contour map 1 to 1.5 sigma`
- `contour to 1.2 sigma`

Sets the contour level in sigma (map RMSD units). With no map number, acts on the active map.

### `map 1 is a difference map`

Mark a map as a difference map.

Examples:

- `map 1 is a difference map`
- `make map 2 a difference map`

Marks the map as a difference map (green/red, contoured either side of zero). With no map number, acts on the active map.

### `set see through mode on`

Turn angle-dependent map transparency on or off.

Examples:

- `set see through mode on`
- `see through mode off for map 2`

Angle-dependent transparency, as in the map properties dialog: the map is more transparent where it faces you and more opaque where it is seen edge-on. It only shows when the map opacity is below 1. With no map number, acts on the active map.

### `smooth map 1 by 2`

Make a smoother (finer-sampled) copy of a map.

Examples:

- `smooth map 1 by 2`
- `smooth map`

Interpolates the map onto a finer grid, making a new map molecule and leaving the original alone. The factor multiplies the existing grid sampling (the default is 1.25, as in Calculate -> Map Tools); larger factors are smoother and use more memory. Unlike 'set map sampling rate' this acts on a map that is already loaded, but it interpolates the existing grid rather than re-transforming the structure factors, so it adds no real detail. With no map number, acts on the active map.


## Files & models

### `copy pocket to a new model`

Copy a selection into a new model.

A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `delete all`

Ask to confirm closing every loaded map and model.

Asks for confirmation before closing every loaded map and model. Type 'delete all confirm' to go ahead.

### `delete all confirm`

Close every loaded map and model (confirmed).

Confirms and carries out 'delete all', closing every loaded map and model.

### `delete map 1`

Delete (close) a map.

Closes the given map, freeing its molecule number.

### `delete model 0`

Delete (close) a model.

Closes the given model, freeing its molecule number.

### `delete molecule 2`

Delete (close) a molecule of either kind.

Closes the given molecule (map or model) by number.

### `fetch 3GP`

Fetch a monomer from the CCD dictionary.

Examples:

- `fetch 3GP`
- `fetch monomer ATP`

Fetches a monomer (by 3-letter code) from the CCD dictionary. Four-or-more character codes are treated as PDB accessions.

### `fetch 1abc`

Fetch coordinates from the PDBe.

Examples:

- `fetch 1abc`
- `fetch pdb 4hhb`

Fetches coordinates from the PDBe. Add "and map" to also fetch maps, or "from pdb-redo" for the re-refined version.

### `fetch 1abc and map`

Fetch coordinates and maps (via EDS).

Fetches coordinates and the 2Fo-Fc / Fo-Fc maps from the Electron Density Server (EDS).

### `fetch 1abc from pdb-redo`

Fetch a re-refined model and maps from PDB-REDO.

Fetches the re-refined model and maps from PDB-REDO.

### `list maps`

List the loaded maps.

Lists the loaded maps with their molecule number and name, marking which are difference maps.

### `list models`

List the loaded models.

Lists the loaded models with their molecule number and name.

### `load dictionary /path/to/LIG.cif`

Load a restraints (monomer) dictionary from a path.

Examples:

- `load dictionary /path/to/LIG.cif`
- `load dictionary ~/dict/*.cif`

Reads one or more restraints (monomer) dictionaries, the same as File > Import CIF dictionary. A wildcard loads every match.

### `load /path/to/model.cif`

Load coordinate, map or MTZ file(s) from a path or wildcard.

Examples:

- `load /path/to/model.cif`
- `load ~/structures/4hhb.pdb`
- `load /path/to/*.pdb`
- `load /path/to/data.mtz`

Loads a file from disk by path, choosing the reader from the extension: coordinates (.pdb, .ent, .cif, .mmcif, .pdbx), a map (.map, .ccp4, .mrc) or reflection data (.mtz). A trailing .gz is handled, and a wildcard (e.g. '*.pdb') loads every matching file. For a restraints dictionary use 'load dictionary'; to fetch from an online database by accession code use 'fetch'.

### `load tutorial`

Load the tutorial model and data, with updating maps switched on.

Examples:

- `load tutorial`
- `load tutorial model and data`

Loads the bundled tutorial dataset, the same as File > Open Tutorial. Both the model AND its data are always loaded - there is no way to get one without the other, and all the phrasings ('load tutorial', 'load tutorial model', 'load tutorial data') do exactly the same thing. You end up with three molecules: the model (tutorial-modern), a 2Fo-Fc map and an Fo-Fc difference map, both computed from the bundled MTZ. The 2Fo-Fc map carries the reflection data and becomes the refinement map, so refinement and rotamer fitting work straight away. Auto-updating maps are then switched on, so both maps recompute as you edit the model; turn that off again with 'set updating maps off'.

### `merge model 2 into model 0`

Merge models into a base model.

Examples:

- `merge model 2 into model 0`
- `merge models 2 and 3 into model 0`

Copies the listed models into the base model (the one after 'into'), which keeps its number; the merged models are hidden and made inactive, as File > Merge Molecules does.

### `save pocket as pocket.pdb`

Save the atoms of a selection to a coordinates file.

Examples:

- `save pocket as pocket.pdb`
- `save chain A side chains to sidechains.cif`

Writes PDB or mmCIF by the file extension. The selection must be in one model. A selection is a name made with 'create selection', or a description such as 'residues near the ligand', 'chain A side chains', 'A45 and A50', 'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like '//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).

### `superpose model 0 onto model 1`

Superpose a copy of one model onto another (SSM).

Superposes the source model onto the target (reference) model by secondary-structure matching (SSM). By default a superposed copy is made, leaving the source model untouched; add 'in place' to move the source model itself instead.

### `superpose model 0 onto model 1 in place`

Superpose one model onto another (SSM), moving it in place.

Moves the source model itself rather than making a superposed copy.


## Settings

### `get the bond thickness`

Report the current default bond thickness.

### `get the contour level of map 1`

Report the current contour level of a map.

With no map number, acts on the active map.

### `get the contour step`

Report the contour-level scroll step for normal maps.

### `get the difference map contour step`

Report the contour-level scroll step for difference maps.

### `get the font size`

Report the current on-screen label font size.

### `get the halo colour`

Report the colour of the selection halos.

### `get the map radius`

Report the current map display radius.

### `get the map sampling rate`

Report the current map sampling rate.

### `get the selection style`

Report how the current selection is highlighted.

### `set bond thickness to 4`

Set the default bond (stick) thickness.

Examples:

- `set bond thickness to 4`
- `set bond thickness 3`

Line/stick thickness for model bonds, in pixels. A whole number; the default is 5.

### `set contour level to 1.5 sigma`

Set the contour level of a map (absolute, or in sigma).

Examples:

- `set contour level to 1.5 sigma`
- `set contour level of map 1 to 0.3`
- `set contour level of map 1 to 2 sigma`

Sets the contour level of a map, in absolute units by default or in sigma when the value ends with 'sigma'. With no map number, acts on the active map.

### `set contour step to 0.1`

Set the contour-level scroll step for normal maps.

Examples:

- `set contour step to 0.1`
- `set contour step 0.05`

How much a scroll changes the contour level of a normal (non-difference) map. See 'set difference map contour step' for difference maps.

### `set difference map contour step to 0.1`

Set the contour-level scroll step for difference maps.

Examples:

- `set difference map contour step to 0.1`
- `set difference map contour step 0.05`

How much a scroll changes the contour level of a difference map.

### `set font size to 2`

Set the on-screen label font size.

Examples:

- `set font size to 2`
- `set font size 3`

Size of on-screen labels: 1 (small), 2 (medium) or 3 (large).

### `set the halo colour to yellow`

Set the colour of the selection halos.

Examples:

- `set the halo colour to yellow`
- `set the halo colour to 0.2 0.8 1`

Colour of the halos drawn around the atoms of the current selection, by name (e.g. yellow, cyan) or as three 0-1 RGB values. The default is pink, 1 0.35 0.75.

### `set map radius to 20`

Set the map display radius (Angstroms).

Examples:

- `set map radius to 20`
- `set map radius 15`

Radius, in Angstroms, of the sphere of density drawn around the screen centre. Larger radii are slower to contour.

### `set map sampling rate to 1.8`

Set the map sampling rate for maps read from now on.

Examples:

- `set map sampling rate to 1.8`
- `set map sampling 2`

Finer sampling (higher rate) makes smoother maps at the cost of memory; typical values are 1.5-2.5. The rate is only read when a map is created from structure factors, so this has no effect on maps already loaded - to smooth one of those, use 'make a smoother copy of map N'.

### `set the selection style to outline`

Choose halos or an outline for the current selection.

Examples:

- `set the selection style to outline`
- `set selection style halos`

How the current selection is highlighted: translucent halos around its atoms (the default), or a green outline like the one around the active residue.

### `set updating maps on`

Turn Coot's auto-updating (sfcalc) maps on or off.

Examples:

- `set updating maps on`
- `set updating maps off`

Turns Coot's auto-updating maps on or off. Coot's auto-updating maps recompute the 2Fo-Fc and difference maps from the reflection data as you edit the model, so density follows the atoms. Needs the refinement map (a map with reflection data attached) and a difference map to be loaded - 'load tutorial' or opening an MTZ provides both. Only one updating-maps session can run at a time.

### `stop updating maps`

Stop Coot's auto-updating (sfcalc) maps.

Turns off auto-updating maps (same as 'set updating maps off'). Coot's auto-updating maps recompute the 2Fo-Fc and difference maps from the reflection data as you edit the model, so density follows the atoms. Needs the refinement map (a map with reflection data attached) and a difference map to be loaded - 'load tutorial' or opening an MTZ provides both. Only one updating-maps session can run at a time.


## Help

### `clear`

Clear the Command terminal.

Empties the Command terminal's output. Your command history (Up and Down) is kept.

### `help find blobs`

Explain one command in full.

Examples:

- `help find blobs`
- `help refine`
- `help find blobs above 3 sigma`

Give a whole command to see what it does and every way to write it, or its first words to list the commands that start that way.

### `help selections`

Show how to describe atoms in selections.

### `help`

List the available commands, grouped by category.

(**
---
title: PDB
category: BioParsers
categoryindex: 3
index: 6
---
*)

(*** hide ***)

(*** condition: prepare ***)
#r "nuget: FSharpAux, 1.1.0"
#r "nuget: FSharpAux.IO, 1.1.0"
#r "nuget: FSharp.Stats, 0.4.3"
#r "nuget: Plotly.NET, 2.0.0-preview.18"
#r "../src/BioFSharp/bin/Release/netstandard2.0/BioFSharp.dll"
#r "../src/BioFSharp.IO/bin/Release/netstandard2.0/BioFSharp.IO.dll"
#r "../src/BioFSharp.BioContainers/bin/Release/netstandard2.0/BioFSharp.BioContainers.dll"
#r "../src/BioFSharp.ML/bin/Release/netstandard2.0/BioFSharp.ML.dll"
#r "../src/BioFSharp.Stats/bin/Release/netstandard2.0/BioFSharp.Stats.dll"

(*** condition: ipynb ***)
#if IPYNB
#r "nuget: FSharpAux, 1.1.0"
#r "nuget: FSharpAux.IO, 1.1.0"
#r "nuget: FSharp.Stats, 0.4.3"
#r "nuget: Plotly.NET, 2.0.0-preview.18"
#r "nuget: Plotly.NET.Interactive, 2.0.0-preview.18"
#r "nuget: BioFSharp, {{fsdocs-package-version}}"
#r "nuget: BioFSharp.IO, {{fsdocs-package-version}}"
#r "nuget: BioFSharp.BioContainers, {{fsdocs-package-version}}"
#r "nuget: BioFSharp.ML, {{fsdocs-package-version}}"
#r "nuget: BioFSharp.Stats, {{fsdocs-package-version}}"
#endif // IPYNB

(**
# PDB parsing and protein structures

[![Binder]({{root}}img/badge-binder.svg)](https://mybinder.org/v2/gh/CSBiology/BioFSharp/gh-pages?filepath={{fsdocs-source-basename}}.ipynb)&emsp;
[![Script]({{root}}img/badge-script.svg)]({{root}}{{fsdocs-source-basename}}.fsx)&emsp;
[![Notebook]({{root}}img/badge-notebook.svg)]({{root}}{{fsdocs-source-basename}}.ipynb)

*Summary:* This example shows how to read and write the coordinate records of PDB files with BioFSharp, how to group them into models, chains and residues,
and how to compute distances, contacts, angles, torsions, and superpositions on a structure.

## The PDB format

The PDB format stores the three-dimensional structure of macromolecules. Every line is a record of 80 characters whose type is given by its first six characters.
The positions of the atoms are stored in the coordinate records:

* `ATOM`: an atom of a standard residue (amino acid or nucleotide)
* `HETATM`: an atom of any other group, e.g. a ligand, an ion, water, or a modified residue
* `TER`: the end of the polymer of a chain
* `MODEL` and `ENDMDL`: the start and end of one model, e.g. one conformation of an NMR ensemble

Each field of a coordinate record has fixed columns:

```text
ATOM      2  CA  MET A   1     -16.763 -22.990  22.365  1.00 30.45           C  
HETATM 1221 FE   HEM A 301     -31.768 -23.602   1.785  1.00 24.44          FE  
TER    1178      GLY A 182                                                      
```

| Columns | Field |
|---|---|
| 7-11 | Atom serial number |
| 13-16 | Atom name |
| 17 | Alternate location indicator |
| 18-20 | Residue name |
| 22 | Chain identifier |
| 23-26 | Residue sequence number |
| 27 | Insertion code |
| 31-54 | X, Y and Z coordinates in Angstrom |
| 55-60 | Occupancy |
| 61-66 | Temperature factor |
| 77-78 | Element symbol |
| 79-80 | Charge |

For further information about the format please visit the [wwPDB format guide](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html).

The examples on this page use the structure of the hemophore HasA, a heme-binding protein of 155 resolved residues with its heme group, a sulfate ion and 66 waters.

## Reading coordinate records

`PDB.readCoordinates` reads all coordinate records of a file. Each line becomes one case of `Coordinate`: `Atom`, `HetAtom`, `Terminator`, `Model` or `EndModel`.
All other records (e.g. `HEADER`, `REMARK`, `SEQRES`) are skipped.
*)

open BioFSharp
open BioFSharp.IO
open BioFSharp.FileFormats.PDB

let fileDir = __SOURCE_DIRECTORY__ + "/data/"
let path = fileDir + "HasA.pdb"

let coordinates = PDB.readCoordinates path |> Array.ofSeq

coordinates.Length
(***include-it***)

(**
A single line can be parsed with `PDB.tryParseCoordinateLine`, which returns `None` for lines that are not coordinate records:
*)

let caLine = "ATOM      2  CA  MET A   1     -16.763 -22.990  22.365  1.00 30.45           C  "

match PDB.tryParseCoordinateLine caLine with
| Some (Coordinate.Atom atom) -> atom.ResidueName, atom.X, atom.Y, atom.Z, atom.TemperatureFactor
| _ -> failwith "not an ATOM record"
(***include-it***)

(**
Missing occupancies and temperature factors, which some programs leave empty, are read as 1.0 and 0.0.

## The structure hierarchy

The coordinate records are a flat list. `Structure.read` groups them into a hierarchy:

* a `Structure` has one or more `Model`s
* a `Model` has `Chain`s, grouped by chain identifier
* a `Chain` has `Residue`s, grouped by sequence number, insertion code and residue name
* a `Residue` has its `Atom`s in file order

Coordinates before the first `MODEL` record belong to model 1, so files without `MODEL` records have exactly one model.
*)

let structure = Structure.read path
let model = structure.Models.[0]

model.Chains |> Array.map (fun chain -> chain.Identifier, chain.Residues.Length)
(***include-it***)

(**
Each residue knows whether it was read from `HETATM` records (`IsHetero`) and whether it belongs to the polymer of its chain (`IsPolymer`), i.e. whether it comes before the `TER` record of the chain.
These two flags are independent: a modified amino acid such as selenomethionine (MSE) is stored as `HETATM`, but it is part of the polymer.
*)

let residues = Structure.residues model

residues
|> Array.filter (fun residue -> not residue.IsPolymer)
|> Array.countBy (fun residue -> residue.Name)
(***include-it***)

(**
`Structure.residues` returns all residues of a model and `Structure.atoms` all atoms, both ordered by chain.
*)

let firstResidue = residues.[0]

firstResidue.Name, firstResidue.SequenceNumber, firstResidue.Atoms |> Array.map (fun atom -> AtomName.toString atom.Name)
(***include-it***)

(**
The atom name keeps the alignment of columns 13-16, so the alpha carbon is `" CA "` and a calcium ion is `"CA  "`.
`Structure.element` returns the element of an atom from the element column, or derives it from the aligned atom name if the column is empty:
*)

let iron =
    residues
    |> Array.find (fun residue -> residue.Name = "HEM")
    |> fun heme -> heme.Atoms |> Array.find (fun atom -> Structure.element atom = "FE")

AtomName.toString iron.Name, Structure.element iron
(***include-it***)

(**
## Writing PDB files

`Structure.write` writes the coordinate records of a structure to a file, and `Structure.toCoordinates` returns them as `Coordinate`s.
The polymer residues of each chain are written first, each chain followed by its `TER` record, and then the other residues (ligands, ions and waters).
`MODEL` and `ENDMDL` records are only written for structures with more than one model.

The chain identifier and the residue name, sequence number and insertion code of each atom are taken from its chain and residue.
To rename a chain, it is therefore enough to change the identifier of the chain:
*)

let renamed =
    { structure with
        Models =
            structure.Models
            |> Array.map (fun model ->
                { model with Chains = model.Chains |> Array.map (fun chain -> { chain with Identifier = "B" }) }
            )
    }

Structure.toCoordinates renamed
|> Array.take 2
|> Array.map Coordinate.toString
(***include-it***)

(*** do-not-eval ***)
Structure.write (fileDir + "HasA_chainB.pdb") renamed

(**
The atoms of `renamed` still have "A" in their own `ChainIdentifier` field, but the written records and the structure read from the file have chain B throughout.
Without such edits, writing a structure and reading the file again gives the same structure.

## Distances and neighbor search

`Structure.distance` computes the distance of two atoms in Angstrom. For example, the atoms within 3 Angstrom of the heme iron that do not belong to the heme or to a water:
*)

Structure.atoms model
|> Array.filter (fun atom -> atom.ResidueName <> "HEM" && atom.ResidueName <> "HOH")
|> Array.filter (fun atom -> Structure.distance iron atom <= 3.0)
|> Array.map (fun atom -> atom.ResidueName, atom.ResidueSequenceNumber, AtomName.toString atom.Name, Structure.distance iron atom)
(***include-it***)

(**
To find all pairs of atoms within a cutoff, `Structure.NeighborSearch` offers two functions with the same result:

* `bruteForce` compares every atom with every other atom. Its runtime grows with the square of the number of atoms.
* `grid` sorts the atoms into cubes with the cutoff as side length and only compares atoms in the same or neighboring cubes. Its runtime grows about linearly with the number of atoms, so it should be used for large structures.

Both return the pairs as indices `(i, j)` into the given atoms with `i < j`:
*)

let heavyAtoms =
    Structure.atoms model
    |> Array.filter (fun atom -> Structure.element atom <> "H")

let pairs = Structure.NeighborSearch.grid 4.0 heavyAtoms

pairs.Length, pairs = Structure.NeighborSearch.bruteForce 4.0 heavyAtoms
(***include-it***)

(**
## Residue contacts and contact maps

`Structure.residueContacts` finds the pairs of residues that have atoms within a cutoff, and `Structure.contactMap` returns the same information as an n x n matrix for the n residues of `Structure.residues model`.
The first argument selects the atoms that are used. A common choice are the alpha carbons with a cutoff of 8 Angstrom:
*)

let isAlphaCarbon (atom: Atom) = AtomName.toString atom.Name = " CA "

let contacts = Structure.residueContacts isAlphaCarbon 8.0 model
let contactMap = Structure.contactMap isAlphaCarbon 8.0 model

contacts.Length, Array2D.length1 contactMap
(***include-it***)

(**
Neighboring residues of a chain are always in contact, since they are bonded. Residues without a selected atom, such as the waters here, have no contacts.
The contacts can be used as the edges of a residue interaction network.

## Angles and torsions

`Structure.angle` computes the angle at the middle atom of three atoms, and `Structure.dihedral` the torsion angle of four atoms around the bond between the second and the third atom.
Both return degrees. The torsion follows the IUPAC convention: it is positive for a clockwise rotation, looking from the second to the third atom.
*)

let atomOf (name: string) (residue: Structure.Residue) =
    residue.Atoms |> Array.find (fun atom -> AtomName.toString atom.Name = name)

Structure.angle (atomOf " N  " firstResidue) (atomOf " CA " firstResidue) (atomOf " C  " firstResidue)
(***include-it***)

(**
### Backbone torsions

`Structure.backboneTorsions` computes the backbone torsions phi, psi and omega of every polymer residue of a chain.
An angle is `None` when one of its atoms is missing, at the start or end of the chain, and at chain breaks, i.e. when the C of one residue and the N of the next are more than 2.0 Angstrom apart.
*)

let backbone = Structure.backboneTorsions model.Chains.[0]

backbone
|> Array.take 3
|> Array.map (fun torsions -> torsions.Residue.Name, torsions.Residue.SequenceNumber, torsions.Phi, torsions.Psi, torsions.Omega)
(***include-it***)

(**
Residues 29 to 44 and 127 to 137 of HasA are not resolved in this structure, so the residues after these gaps have no phi angle, like the first residue of the chain:
*)

backbone
|> Array.filter (fun torsions -> torsions.Phi.IsNone)
|> Array.map (fun torsions -> torsions.Residue.Name, torsions.Residue.SequenceNumber)
(***include-it***)

(**
The phi and psi angles of all residues give the data of a Ramachandran plot.

### Side-chain torsions

`Structure.sideChainTorsions` computes the side-chain torsions chi1 to chi5 of an amino acid from its standard atom names.
An angle is `None` if the amino acid has no such angle (e.g. alanine has none and tyrosine has chi1 and chi2) or one of its atoms is missing.
*)

let tyrosine = residues |> Array.find (fun residue -> residue.Name = "TYR")
let sideChain = Structure.sideChainTorsions tyrosine

tyrosine.SequenceNumber, sideChain.Chi1, sideChain.Chi2, sideChain.Chi3
(***include-it***)

(**
For symmetric groups, such as CD1 and CD2 of tyrosine, the angle uses the atom named first, so it depends on the atom naming of the file.

## Superposition and RMSD

`Structure.rmsd` computes the root-mean-square deviation of two atom arrays, where the atoms at the same index correspond to each other.
`Structure.superpose` moves and rotates atoms onto matching reference atoms so that their RMSD is minimal. Only proper rotations are used, so a structure is never mirrored.

As an example, a copy of the alpha carbons is rotated by 30 degrees around the z axis and moved by 10 Angstrom:
*)

let alphaCarbons = Structure.atoms model |> Array.filter isAlphaCarbon

let rotateAndMove (atom: Atom) =
    let a = 30.0 * System.Math.PI / 180.0
    { atom with
        X = cos a * atom.X - sin a * atom.Y + 10.0
        Y = sin a * atom.X + cos a * atom.Y
    }

let rotated = alphaCarbons |> Array.map rotateAndMove

Structure.rmsd alphaCarbons rotated
(***include-it***)

(**
Superposing the copy back onto the original removes the rotation and translation:
*)

Structure.rmsd alphaCarbons (Structure.superpose alphaCarbons rotated)
(***include-it***)

(**
`Structure.superposition` returns the rotation and translation as a function instead, which can be applied to any atom.
This way, two structures can be superposed on a subset of atoms, e.g. the alpha carbons of a rigid core, and the whole structure can then be moved:
*)

let move = Structure.superposition alphaCarbons rotated

let movedAtoms =
    Structure.atoms model
    |> Array.map rotateAndMove
    |> Array.map move

Structure.rmsd (Structure.atoms model) movedAtoms
(***include-it***)

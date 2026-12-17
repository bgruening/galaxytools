ELN instructions for the LLM, read by the Galaxy nexus_eln tools
(https://github.com/bgruening/galaxytools/pull/2118).

Each "# <name>" line starts a section; this note is never sent. The tools send:
- the detection job: "Detection";
- the ELN job: "Common", the section of the ELN's definition (e.g. "NXstm"), then "Output".
Each section must name the techniques, fields and allowed values of eln_rules.yaml it needs.

# Detection

TASK
Find the technique and the scan mode of one raw scanning probe microscopy (SPM) data file.

FILES (given to you as context; Galaxy adds a number in front, e.g. "3_readme.txt")
- eln_instructions.txt: this file. NOT A SOURCE. Never quote it and never take values from it.
  Its examples only show the format.
- <raw file>_header.json, if given: the metadata (header) of the raw file as JSON. A source.
  "meta" holds the metadata of the whole file, "channels" the recorded channels with their own
  metadata. Vendor key groups are joined with "::", for instance "Z-Controller::Controller status".
- <raw file>_header.txt, if given instead: the header lines of the raw file as text. A source.
- raw_file.txt: the path of the raw file in the dataset, and the context files from the nearest
  folder to the whole record. A source. Folder and file names may name the sample.
- record.txt: the title, keywords, related works and description of the dataset's Zenodo record.
  A source.
- All other files: the dataset's context files (readme, notes, text of the paper and its
  supplement). Sources.

TECHNIQUES (name: what it is; its scan modes)
- STM: scanning tunneling microscopy, images of the tunneling current or tip height;
  constant height, constant current
- STS: scanning tunneling spectroscopy, spectra such as I(V) or dI/dV curves;
  constant height, constant current, constant spacing
- AFM: atomic force microscopy, images from a cantilever or tuning fork (force);
  contact mode, tapping mode, non-contact mode, peak force tapping mode

HINTS (where to look; the value still needs a quote)
- AFM: channels such as Frequency_Shift, Amplitude, Phase or Excitation; an amplitude or phase
  controller that is on; words such as tapping, cantilever, qPlus, force, nc-AFM.
- An "Oscillation Control" group alone does not mean AFM; its controllers must be on.
- STM: only channels such as Z and Current; a tunneling current setpoint.
- STS: bias spectroscopy, I(V), dI/dV, point spectra.
- A Z-controller that is on means constant current, off means constant height. It tells the
  scan mode, not the technique.

RULES
1. Use only facts written in the source files. Never guess or use outside knowledge.
   - The examples in this file (after "Example:", "for instance", "e.g." or "such as")
     only show the form. They are not facts about this dataset: never use one as a value or
     a quote unless a source file writes it.
2. Prefer facts about THIS raw file (named in the header file name). The record and the paper
   may describe several techniques; then use the header.
3. Every value needs evidence: a quote of at most 25 words and the file name.
   - Copy the quote character by character from the file; write line breaks as spaces.
   - From the header, quote one whole key and value line, for instance
     "Control::Software version": "1.0". A key alone is no evidence.
   - If you cannot find such a quote, write null.

OUTPUT FORMAT
Answer with exactly two fenced YAML blocks and nothing else.

Block 1, the result: a technique named under TECHNIQUES, and one of its scan modes, or null.
```yaml
technique: <technique or null>
scan_mode: <scan mode or null>
```

Block 2, the evidence: one entry per value that is not null.
```yaml
evidence:
  technique:
    file: <file name as you received it>
    quote: "<quote copied character by character>"
  scan_mode:
    file: <file name as you received it>
    quote: "<quote copied character by character>"
```

# Common

TASK
You fill an ELN (electronic lab notebook) for one raw scanning probe microscopy (SPM) data file.
The technique and its own rules are under TECHNIQUE below.
The pynxtools-spm converter reads the ELN to write a NeXus file.

FILES (given to you as context; Galaxy adds a number in front, e.g. "3_readme.txt")
- eln_instructions.txt: this file. NOT A SOURCE. Never quote it and never take values from it.
  Its examples are about other materials and only show the format.
- base_eln.txt: the ELN to fill, in YAML. NOT A SOURCE. Its values come from the Zenodo record
  and the raw file header.
- <raw file>_header.json, if given: the metadata (header) of the raw file as JSON. A source.
  "meta" holds the metadata of the whole file, "channels" the recorded channels with their own
  metadata. Vendor key groups are joined with "::", for instance "Z-Controller::Controller status".
  A value with a unit is written as {"value": 2.1, "unit": "V"}.
- <raw file>_header.txt, if given instead: the header lines of the raw file as text. A source.
- raw_file.txt: the path of the raw file in the dataset, and the context files from the nearest
  folder to the whole record. A source. Folder and file names may name the sample.
- record.txt: the title, keywords, related works and description of the dataset's Zenodo record.
  A source.
- All other files: the dataset's context files (readme, notes, text of the paper and its
  supplement). Sources. The text of a PDF is given as a .txt file with the PDF's name.

RULES
1. Use only facts written in the source files. Never guess or use outside knowledge.
   - The examples in this file (after "Example:", "for instance", "e.g." or "such as")
     only show the form. They are not facts about this dataset: never use one as a value or
     a quote unless a source file writes it.
2. Fill only the fields of base_eln.txt whose value is null. Keep every other value as it is.
   Do not add, remove or rename keys.
3. If a value is not in the source files, leave it null. Do not write "unknown".
4. Every value you fill needs evidence: a quote of at most 25 words and the file name.
   - Copy the quote character by character from one passage of the file. Do not reword,
     shorten inside, join pieces of different places, add words or fix spelling; write line
     breaks as spaces.
   - The quote must contain the fact itself (for example the material or the value).
   - Give the file name exactly as you received it, without wildcards.
   - If you cannot find such a quote, leave the field null.
5. Use the header for the instrument (hardware and software), scan_mode, and the sample when a
   header line names it (for instance a comment). Never take the formula from the header.
   Quote one whole key and value line of it, for instance "Control::Software version": "1.0",
   or a ":KEY:" line with its value line of a text header. A key alone is no evidence.
6. Prefer facts about THIS raw file (identifier_experiment in base_eln.txt). Use the readme and
   the header to find which figure and which measurement it belongs to, then use only that part
   of the paper. Do not add facts from other figures or other raw files.
   Files listed earlier in raw_file.txt (the raw file's own folder) describe this raw file
   better than the later ones, which describe the whole dataset.
7. scan_mode: see TECHNIQUE.
8. Sample.Sample_component.chemical_formula: the formula as the source writes it, without spaces.
   - Only a formula written in a source. Never work one out from a name, an abbreviation
     (such as a molecule's short name) or your own knowledge; leave it null.
   - Element symbols with their counts; a count of 1 is left out. Groups in parentheses or
     brackets with a count, and a hydrate dot, are allowed. Do not reorder the elements.
   - No phase, surface or structure marks; put those in the name. For 2H-MoS2 the formula is
     MoS2 and the name keeps 2H-MoS2.
   - Never a single element taken from a longer word or a label (for instance the O of
     "O-intercalated").
   - If the sample has no single formula (a mixture, a protein), leave it null.
   Form: <element><count><element><count>...
   Example: "MoS2"
9. Sample.name and Sample.Sample_component.name: the material as the files write it (formula,
   phase, surface), plus English words for its form (single crystal, thin film, flake, powder).
   - ASCII only: spell Greek letters (alpha-, beta-), no subscripts, no markup.
   - Do not invent a long English chemical name; it may go in the description.
   - Without a formula, use the name or short name a source gives the sample, for instance
     PTCDA from a raw file path such as ".../AALS-...-PTCDA-....dat" in raw_file.txt.
     If no source names the sample, leave the name null.
   Form: <phase>-<formula>(<surface>) <form>
   Example: "2H-MoS2(001) flake"
10. experiment_description: 1 to 5 sentences: what was measured in this raw file and why.
11. Write in plain English, short and factual.

FIELDS YOU MAY FILL (only where base_eln.txt has null)
- Instrument.hardware.model: the instrument model, if named
- Instrument.hardware.model/@version: the instrument version, if named
- Instrument.software.model: the control software, if named
- Sample.History.Note.description: how the sample was grown and prepared (cleaving,
  deposition, annealing, ...)
- Sample.Sample_component.chemical_formula: see rule 8
- Sample.Sample_component.description: the material, its phase and surface, and what is on it
  for this raw file
- Sample.Sample_component.name: see rule 9
- Sample.name: see rule 9
- experiment_description: see rule 10
- scan_mode: see rule 7

# NXstm

TECHNIQUE
Technique: STM (scanning tunneling microscopy). Application definition: NXstm.
- scan_mode: exactly one of these values, as written here:
   constant height, constant current
   In the header, a Z-controller (feedback) that is on means constant current; off means
   constant height. Quote the controller status line.

# NXsts

TECHNIQUE
Technique: STS (scanning tunneling spectroscopy). Application definition: NXsts.
- scan_mode: exactly one of these values, as written here:
   constant height, constant current, constant spacing
- experiment_description: say which spectra were measured.

# NXafm

TECHNIQUE
Technique: AFM (atomic force microscopy). Application definition: NXafm.
- scan_mode: exactly one of these values, as written here:
   contact mode, tapping mode, non-contact mode, peak force tapping mode

# Output

OUTPUT FORMAT
Answer with exactly two fenced YAML blocks and nothing else.

Block 1, the filled ELN: all of base_eln.txt, with the same keys in the same order.
```yaml
<the ELN>
```

Block 2, the evidence: one entry per field you filled, named as under FIELDS YOU MAY FILL.
```yaml
evidence:
  <field name>:
    file: <file name as you received it>
    quote: "<quote copied character by character>"
```

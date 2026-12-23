# Lesson 0. From living cell to count table

English | [فارسی](00_from_cell_to_counts.fa.md)

**Goal:** understand what happens in the lab before you get a count table, so you can tell a biological signal from a lab problem.

There is nothing to run in this lesson. Lesson 1 starts with a finished table of genes and cells. Here we follow the cells until that table exists.

<img src="../figures/lesson0/overview_en.png" width="760" alt="Cells and gel beads meet in a narrow channel, and oil cuts the stream into droplets">

The whole method rests on one idea: put each cell in a droplet with one gel bead. The bead gives every RNA from that cell the same barcode. Then everything is read together, and the barcode tells us which cell each RNA came from.

The order is **cells, chip and instrument, library, sequencing, Cell Ranger**. The Chromium run comes before library preparation, because the barcode is added inside the droplet.

> **Which kit?** The numbers here are for the 10x Genomics GEM-X Single Cell 3′ v4 kit. The course data are from 2017 and were made with an older kit. The logic is the same, but volumes, temperatures and barcode details differ. This page explains the method and does not replace the User Guide of your own kit.

## 0.1 Design the experiment

<img src="../figures/lesson0/01_en.png" width="480" alt="Two groups with three separate donors each">

* **Replicates:** to compare two groups, use at least 3 donors per group. Thousands of cells from one person are still one sample. Lesson 7 comes back to this.
* **Cells or nuclei:** fresh tissue that comes apart easily suits whole cells. For frozen or difficult tissue such as brain, use nuclei.
* **Cell number:** if your cell type is 1 % of the sample, 10,000 cells give you about 100 of them.
* **Batch:** put controls and patients in every working day. If all controls run today and all patients tomorrow, you cannot separate disease from day.

## 0.2 Make a single-cell suspension

<img src="../figures/lesson0/02_en.png" width="480" alt="Tissue is dissociated and filtered into single cells">

The goal is living cells, separated, without clumps or debris. No later step can repair a poor suspension.

1. **Dissociate.** Mince the tissue and use a suitable enzyme, for example collagenase or papain. For adherent cultures, Accutase or TrypLE. Keep it short: warm enzyme switches on stress genes, and you will see them in your data.
2. **Stop the enzyme** and spin gently, for example about 300 g for 5 minutes. Optimise this for your cells.
3. **Wash** in PBS without calcium and magnesium, with 0.04 % BSA so the cells do not stick. Keep EDTA out of the final buffer, because it binds the magnesium that the reverse transcriptase needs.
4. **Filter** through a 40 µm strainer.
5. If needed, lyse red blood cells, remove dead cells or sort by FACS.

Pipette slowly with wide-bore tips. A broken cell releases its RNA into the liquid, and that RNA ends up in every droplet.

## 0.3 Count and check viability

<img src="../figures/lesson0/03_en.png" width="480" alt="Counting live and dead cells on a grid">

* **Count** two or three times, with trypan blue or a fluorescent stain such as AO/PI.
* **Viability:** 90 % or more is good. Below 70 % it is usually better not to load.
* **Concentration:** 700 to 1,200 cells/µl for up to 10,000 target cells, and 1,300 to 1,600 cells/µl for 10,000 to 20,000.
* **Clumps?** Filter again, then count again.
* Keep the cells on ice and load as soon as you can.

**Example.** You want 10,000 cells, your suspension has 1,000 cells/µl, and you assume that 65 % are recovered:

```
10,000 / 0.65 / 1,000 = about 15.4 µl
```

This shows the logic. Take the real volume from the table in the User Guide.

## 0.4 Load the chip and run the Chromium

<img src="../figures/lesson0/04_en.png" width="480" alt="One lane of the chip: master mix with cells, gel beads, partitioning oil">

1. Prepare the Master Mix on ice: RT reagent, template switch oligo (TSO), reducing agent and RT enzyme.
2. Fill unused lanes with 50 % glycerol.
3. Add the cells to the Master Mix just before loading.
4. Load in order: row 1 Master Mix with cells (60 µl), row 2 gel beads (60 µl), row 3 partitioning oil (2 × 125 µl).
5. Start the instrument at once. The run takes about 6 minutes.
6. Collect 100 µl of emulsion slowly. It should look even and cloudy. A clear lane suggests a clog or a wetting failure.

Never leave out the oil. Without it no droplets form, and the instrument can be damaged.

## 0.5 Inside the droplet

<img src="../figures/lesson0/05_en.png" width="480" alt="Gel bead oligo with cell barcode, UMI and poly(dT) catching an mRNA">

Each droplet is its own small reaction. The bead dissolves, the cell lyses, and the poly(A) tail of the mRNA binds the poly(dT) on the bead oligo. Reverse transcription (48 °C for 45 minutes, then 85 °C for 5 minutes) makes cDNA that carries two labels:

* **Cell barcode, 16 bases:** which cell?
* **UMI, 12 bases:** which original molecule?

PCR later makes many copies of each molecule. All copies share one UMI, so they are counted once. This is why the table in Lesson 1 holds UMI counts and not read counts.

## 0.6 Amplify and check the cDNA

<img src="../figures/lesson0/06_en.png" width="480" alt="A good cDNA trace is one broad hump between 200 and 9,000 base pairs">

Now the droplets are broken and everything is mixed. That is fine, because the RNA is already labelled. The cDNA is cleaned with magnetic beads and amplified: 13 cycles for fewer than 500 cells, 12 for 501 to 6,000, and 11 above that.

Then look at the trace on a Bioanalyzer or TapeStation. This is the most important checkpoint of the whole experiment. If the cDNA is very low or degraded, do not spend money on sequencing.

## 0.7 Build the library

<img src="../figures/lesson0/07_en.png" width="480" alt="Full length cDNA is cut, given an adaptor and then a sample index">

The cDNA is too long for an Illumina sequencer and lacks the right ends. So 25 % of it is cut, size selected, joined to an adaptor and amplified with a **sample index**, which tells samples apart. The remaining 75 % is your backup.

The cut is random, and only the piece still attached to the barcode is read. This is why the data come from the **3′ end** of each gene and say little about splicing.

A peak below 200 bp means adaptor dimer. Repeat the bead clean-up before sequencing.

## 0.8 Sequence

<img src="../figures/lesson0/08_en.png" width="480" alt="Read 1 covers the barcode and UMI, Read 2 covers the gene">

| Read | Cycles | What it tells you |
|---|---|---|
| Read 1 | 28 | cell barcode (16) and UMI (12) |
| i7 and i5 | 10 each | which sample |
| Read 2 | 90 | which gene |

Plan at least 20,000 read pairs per cell. For 10,000 cells that is 200 million read pairs.

## 0.9 From FASTQ to the count table

<img src="../figures/lesson0/09_en.png" width="480" alt="Barcode rank plot with a steep drop between cells and empty droplets">

Cell Ranger aligns the reads, corrects barcodes, counts UMIs and decides which barcodes are real cells.

```bash
cellranger count --id=sample1 \
  --transcriptome=/path/refdata-gex-GRCh38-2024-A \
  --fastqs=/path/fastqs \
  --sample=sample1 \
  --create-bam=true
```

Open `web_summary.html` first. In the barcode rank plot, a steep drop separates cells from empty droplets. If there is no clear drop, there was a lot of free RNA or the cells were in poor condition.

The result is a table with genes in rows, cells in columns and UMI counts inside. The whole path on one illustrated page, analysis included, is in the [step by step guide](https://noahfereydouni.github.io/single-cell-guide.html?lang=en). The table is also where [Lesson 1 in Python](../python/01_loading.ipynb) and [Lesson 1 in R](../r/01_loading.md) begin.

## What you see in the data, and where it comes from

| In the data | Possible cause in the lab | Lesson |
|---|---|---|
| High mitochondrial share | Cells damaged during dissociation or waiting | 2 |
| Few genes per cell | Empty droplets, damaged cells, or cells with little RNA | 2 |
| Two cell types in one barcode | Two cells in one droplet, about 0.4 % per 1,000 cells recovered with GEM-X | 1, 2 |
| Haemoglobin in every cell | Free RNA from broken red blood cells | not covered, see SoupX or CellBender |
| Clusters that follow the working day | Batch effect from the design | not covered, the course uses one sample |

## Exercises

1. You want 5,000 cells. Your suspension has 800 cells/µl and you assume 65 % recovery. How many µl do you need?
2. Two reads have the same cell barcode, the same UMI and the same gene. Are they one molecule or two? What if only the UMI differs?
3. In Lesson 1, human and mouse cells were mixed on purpose, and a few barcodes contain both. Which doublets can this trick not show?
4. A sample has a good cDNA trace but no steep drop in the barcode rank plot. What would you check first?

<details>
<summary>Answers</summary>

1. 5,000 / 0.65 / 800 = about 9.6 µl.
2. One molecule, copied by PCR. If only the UMI differs, they are two molecules.
3. Human with human, and mouse with mouse. The true doublet rate is therefore higher than the share of mixed barcodes.
4. Viability and washing, because both affect free RNA, and whether the emulsion looked even after the run.

</details>

## Sources

* 10x Genomics, [Chromium GEM-X Single Cell 3′ v4 User Guide, CG000731 Rev B](https://crtp.ccr.cancer.gov/sf/wp-content/uploads/sites/2/2024/09/CG000731_ChromiumGEM-X_SingleCell3v4_UserGuide_RevB.pdf): volumes, temperatures, cycles and read lengths
* 10x Genomics, [Sample preparation FAQ](https://10xgenomics.com/blog/faqs-about-single-cell-sample-preparation-covering-the-basics): viability and buffer
* EPFL Gene Expression Core Facility, [Guidelines for 3′ v4](https://www.epfl.ch/research/facilities/gene-expression-core-facility/wp-content/uploads/2025/11/Guidelines-10XG-3GE-scRNA-seq-v4-by-GECF-vA.21.pdf): doublet rates

Spin speed, the 70 % viability limit and the 65 % recovery are common working values, not official kit limits. The plots are drawn for teaching and do not show real data. This lesson is independent and not affiliated with 10x Genomics.

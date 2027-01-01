# Preparing and adding files to HiGlass

## Acquiring Gene and Exon Annotation Files

This creates a BED file where the exons are set in blockSizes and blockStarts columns

1. Go to [https://useast.ensembl.org/biomart/martview](https://useast.ensembl.org/biomart/martview)
2. Choose organism dataset
3. Click "Attributes", and hit the Structures radio button
4. Click the following filters in this order (to simulate a BED file):
   1. Chromosome/scaffold name
   2. Gene start (bp)
   3. Gene end (bp)
   4. Gene name
   5. Transcript count (this won't be used)
   6. Strand
5. Check "Unique results only" and download as TSV. This is the genes file.
6. Remove header line from file
7. Change "1" strand numbers to "+", Change "-1" to "-"
   1. `awk -F'\t' -v OFS='\t' '{gsub(/-1/, "-", $6); gsub(/1/, "+", $6); print}' mm10.gene.txt > mm10.gene.fixed.txt`
8. Click the following filters in this order:
   1. Chromosome/scaffold name
   2. Exon start (bp)
   3. Exon end (bp)
   4. Gene name
   5. Transcript count (this won't be used)
   6. Strand
9. Check "Unique results only" and download as TSV. This is the exons file
10. Remove header line from file
11. Change "1" strand numbers to "+", Change "-1" to "-"
    1. `awk -F'\t' -v OFS='\t' '{gsub(/-1/, "-", $6); gsub(/1/, "+", $6); print}' mm10.exon.txt > mm10.exon.fixed.txt`
12. Convert both files to UCSC "chr" annotation as the next step needs that format
    1. python \~/ucsc\_utils/chromToUcsc \-i \<file.bed\> \-o \<file.renamed.bed\> \-a [https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chromAlias.txt](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chromAlias.txt)
    2. If script errors because of a chromosome that wasn't found, pass in \-s to the command.
    3. Works with any tab-file.  If binary, like BAM, just pipe in then back out using that tool (like samtools)
13. Time to sort both files
    1. Get chromosome ordered file from [https://github.com/pkerpedjiev/negspy/blob/master/negspy/data](https://github.com/pkerpedjiev/negspy/blob/master/negspy/data/mm10/chromInfo.txt)
    2. bedtools sort \-i \<file.renamed.bed\> \-faidx \<assembly\>.chromInfo.txt \> \<file.sorted.bed.
    3. \-faidx "chrom sizes" argument must define chromosome order in first column
    4. This will error if there is a chromosome (i.e. random scaffold) in the bed file but not in the chromInfo file.
    5. Genomes should have the same chromosomes per version (i.e. mm10 to mm39), so you can just update the sizes. Do not leave an empty line in the file.
       1. This is assuming you don't care about the random scaffolds, which will have different IDs. Just delete the scaffolds
       2. Sizes can be obtained from UCSC [https://hgdownload.gi.ucsc.edu/goldenPath/mm39/bigZips/mm39.chrom.sizes](https://hgdownload.gi.ucsc.edu/goldenPath/mm39/bigZips/mm39.chrom.sizes) example using mm39
    6. The chromInfo.txt file needs to also be copied to the "https://umgear.org/tracks/genomes/<assembly>"" directory
14. Combine both files into one BED8 file
    1. Run `gEAR/bin/convert_exon_bed_to_bed6and2.sh gene.bed exon.bed gene8.bed`
    2. For each gene, this adds all exons as a list of exonStart and exonEnd columns.  A lot of Gosling examples use this (see "Way 1" above)
    3. I renamed these as {genome}.annotation.bed
15. tar up all the annotation.bed files and send to the higlass-manage-prod server… unzip
    1. Or just pass the single bed file instead if copying just one.
    2. If genome (i.e. mm39) is not in the negspy list of genomes, copy the chromInfo.txt file you made with the chromosome order and sizes.
16. Turn into a beddb file
    1. scp onto higlass-manage-prod, and ssh in
    2. `cd \~/higlass/bin`
    3. `source .activate` to activate the venv
    4. If genome was not in negspy you need to ingest the chromInfo.txt you copied over
       1. I don't think this is actually needed.
       2. `higlass-manage ingest \--filetype chromsizes-tsv \--datatype chromsizes \--assembly {genome} /tmp/{genome}.chromInfo.txt`
    5. `clodius aggregate bedfile –assembly={genome} {genome}.annotation.bed`
       1. If using a custom assembly, add "--chromsizes-filename \<filepath\>" to the command.
    6. I was not able to run clodius on galGal6
    7. The "assembly" argument genomes are retrieved from negspy
17. Ingest with Higlass
    1. `higlass-manage ingest {genome}.annotation.bed.beddb`

## Hi-C file ingest (manual)

NOTE: These commands are run as part of the epigenome uploader in gEAR. You do not need to run these manually.

Example files at https://server.gosling-lang.org/api/v1/tilesets/?t=cooler

1. Convert .hic to .mcool (multi-resolution Cooler file)
   1. hic2cool.hic2cool\_convert(\<infile\>, \<outfile\>, 0\) ([https://github.com/4dn-dcic/hic2cool/](https://github.com/4dn-dcic/hic2cool/))
2. Ingest .mcool file to use in HiGlass
   1. Check [https://docs.higlass.io/higlass\_server.html\#uploading-data-post](https://docs.higlass.io/higlass_server.html#uploading-data-post)

## Splice junction (bigInteract) tracks (manual)

Gosling can't read a bigInteract file directly. It reads splice junctions from a HiGlass "beddb" tileset, which the track names in its `gos_url` setting. gEAR's uploader doesn't build that tileset yet, and it refuses a bigInteract track that has no `gos_url`. Until it does, an admin with access to the HiGlass server (for now, @adkinsrs) builds the tileset by hand.

A splice-junction track needs two files:

* the bigInteract file, as the track's `bigDataUrl`, used by "View in UCSC Genome Browser"
* the beddb tileset, as the track's `gos_url`, used by Gosling

These steps start from a STAR `SJ.out.tab` file. They have been run on one dataset so far.

### 1. Convert the STAR file to bigInteract (UCSC)

```bash
cd ~/git/gEAR/bin
python convert_STAR_sj_tab_into_biginteract.py --star_file=<SJ.out.tab> --chromsizes_file=<genome.chromSizes.txt> \
    --output_file=/path/to/<SJ.biginteract> --bedtobigbed_path=/path/to/bedToBigBed
```

* star_file: the splice-junctions tab file from STAR. Remove any chromosome entries that are not in the chromSizes file.
* chromsizes_file: sorted chromosomes with their sizes. One should exist for each assembly. Ask @adkinsrs if you can't find it.
* output_file: path for the bigInteract file. Suggested extensions are .bi or .biginteract.

Notes on the current script:

* Run it from `bin/`. It reads the UCSC bigInteract schema from `./interact.as`, which is kept in `bin/`.
* Give `--output_file` a directory part. The script writes its temporary BED files (`temp.bed` and `temp.bed.sorted`) next to the output and leaves them there.
* It copies STAR's columns as they are. The strand is STAR's number (0 undefined, 1 +, 2 -), not `+`, `-` or `.`, and the intron start is STAR's 1-based position, not a 0-based BED start. Neither affects the Gosling display. These are tracked in issue #1429.

### 2. Build the beddb tileset (Gosling)

The tileset is built from the STAR file, not from the bigInteract file. Gosling's bigInteract track draws each arc from column 2 (start) to column 3 (end) of the tileset. STAR's first four columns (chrom, start, end, strand) fit that layout.

1. scp the STAR file and the assembly's chromInfo file onto the "higlass-manage-prod" server, then ssh in
2. `cd ~/higlass/bin`
3. `source .activate` to activate the venv
4. `clodius aggregate bedfile --assembly {genome} --chromsizes-filename /tmp/{genome}.chromInfo.txt SJ.out.tab`
5. `higlass-manage ingest SJ.out.tab.beddb`

### 3. Point the track at the tileset

Take the tileset UID from the `higlass-manage ingest` output, and set the track's `gos_url` to the tileset_info URL:

```text
gos_url <higlass_hostname>/api/v1/tileset_info/?d=<uid>
```

This is the same URL form gEAR stores for Hi-C tracks after it ingests their .mcool file (`ingest_mcool_into_higlass` in `lib/gear/trackhub.py`). Set the track's `type` to `bigInteract`. The optional `gos_flip on` setting draws the arcs downward, for example to tell two strands apart.

### Possible future work

This is deferred until more datasets need it. The idea is to start from the bigInteract file alone. At upload, gEAR would read the bigInteract file, write chrom, start, end and strand to a 4-column BED, aggregate it with clodius, ingest it into HiGlass, and set `gos_url`, as it already does for Hi-C. Tilesets built from STAR files will keep working.

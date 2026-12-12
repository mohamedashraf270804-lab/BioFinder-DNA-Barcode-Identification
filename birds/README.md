# BioFinder | Birds
Extract the ZIP and open gallery.html locally. Species photos are illustrations from iNaturalist, not the specimens sequenced. Blank image fields indicate no bundled photo. Commons category links are optional lookups and may have no results.

## Files
- reference.fasta has one sequence per two-part scientific label. The first header token is the GenBank accession with version.
- queries.fasta contains other accessions from represented labels. Query IDs are shuffled with seed 10. Keep answers.csv out of matching. It maps query IDs to accessions and expected labels.
- demo_reference.fasta and demo_queries.fasta are subsets for the illustrated collection. Their IDs match the full files. Do not append them to the full collection.
- birds.csv maps labels to images. records.csv gives source links, lengths and roles. credits.csv records image attribution and terms.
- For a quick check start with one query. An exhaustive full run is expensive for pure Python alignment.

## Origin and selection
Smithsonian National Museum of Natural History bird barcodes, GenBank JQ173884–JQ176686. https://pmc.ncbi.nlm.nih.gov/articles/PMC3234427/
Kept COI records with 630–720 unambiguous DNA letters and a simple alphabetic species epithet. Labels use the first two scientific name tokens from GenBank, grouping subspecies. Names can reflect historical taxonomy. No sequence changes. For each label the record closest to 652 bases is the reference, with ties broken by accession. Other records are queries. Different accessions need not represent independent individuals. A query matching any full reference string is marked 1 in answers.csv. Report those cases separately. Some taxa have only one record and no held-out queries. No unknown-class or simulated mutation evaluation is included.

## Photos
Unmodified medium files from iNaturalist default photos matched by scientific name. Keep credits with photos and display creator, source and license when using them. NC limits reuse to noncommercial purposes. SA requires matching license terms for adaptations. See the linked photo pages for exact terms. Do not relicense images as code.
https://help.inaturalist.org/en/support/solutions/articles/151000169918

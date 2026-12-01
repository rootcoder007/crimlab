# Police oversight reports and open data

Reading the text of police oversight reports into fields, and loading
tables of the project’s open data service.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Police oversight reports

### Text of a police oversight report

[`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md):
Turns the page of a report published by a police oversight body (a
civilian investigation unit, an ombudsman, an inspector) into the plain
text its other tools read: markup removed, each paragraph, heading, list
item and table row on a line of its own, so that section headings stand
alone, and character entities decoded. Use it to read or search saved
reports without a browser, or before the rules that code them.

``` r

ovrtxt("<h2>The Team</h2><p>Number of investigators assigned: 3</p>")
#> [1] "The Team\n\nNumber of investigators assigned: 3"
ovrtxt("<p>WO\n#1 Interviewed</p><p>WO&nbsp;#2 Interviewed</p>")
#> [1] "WO #1 Interviewed\n\nWO #2 Interviewed"
ovrtxt("a  b\r\nc", html = FALSE)
#> [1] "a b\nc"
```

### Dates written out in reports, as ISO dates

[`ovrdte()`](https://rootcoder007.github.io/crimlab/reference/ovrdte.md):
Finds the first date written in each text, in English or French, and
gives it as `YYYY-MM-DD`, the form that sorts and that
[`as.Date()`](https://rdrr.io/r/base/as.Date.html) reads.
`"January 5, 2023"`, `"Jan. 5th 2023"`, `"5 January 2023"`,
`"5th of January, 2023"`, `"5 janvier 2023"` and `"2023-01-05"` all give
`"2023-01-05"`.

``` r

ovrdte(c("January 5, 2023", "le 1er février 2021", "no date"))
#> [1] "2023-01-05" "2021-02-01" NA
ovrdte("On February 30, 2023 or rather March 2, 2023, the SIU ...")
#> [1] "2023-03-02"
as.Date(ovrdte("Date: April 28, 2023"))
#> [1] "2023-04-28"
```

### Field schemas for coding police oversight reports

[`ovrsch()`](https://rootcoder007.github.io/crimlab/reference/ovrsch.md):
The fields a preset reads from each report, and the rule, cues and
section of each: a data frame that
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
takes as `schema`. Copy it and change rows, or write one of the same
columns, to code the reports of any oversight body; nothing in the rules
is tied to one agency.

``` r

s <- ovrsch()
s[, c("name", "rule")]
#>                             name   rule
#> 1                    case_number  after
#> 2                 police_service   name
#> 3           date_of_incident_iso   date
#> 4          date_siu_notified_iso   date
#> 5  date_of_director_decision_iso   date
#> 6              siu_investigators    num
#> 7    siu_forensics_investigators    num
#> 8    number_of_witness_officials    tag
#> 9   number_of_civilian_witnesses    tag
#> 10   number_of_subject_officials    tag
#> 11                  age_affected before
#> 12           sex_gender_affected   word
#> 13           charges_recommended   flag
#> 14                directors_name   prev
#> 15              location_of_call  after
#> 16             specific_injuries   sent
#> 17          relevant_legislation  lines
# a field of one's own: the date a complaint came in
s2 <- rbind(s, data.frame(name = "date_received", rule = "date",
                          cue = "received the complaint", alt = "",
                          sect = "",
                          desc = "the date the complaint came in"))
tail(s2[, c("name", "rule", "cue")], 2)
#>                    name  rule                    cue
#> 17 relevant_legislation lines                Section
#> 18        date_received  date received the complaint
```

### Code police oversight reports into fields

[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md):
Reads the fields of a schema from each report: the dates, the counts of
officials and witnesses, the service, the outcome and whatever else the
schema names, each by its rule (see
[`ovrsch()`](https://rootcoder007.github.io/crimlab/reference/ovrsch.md)).
The rules are deterministic and offline, so the same report always gives
the same row, and a folder of saved reports becomes a data set whose
every value can be traced to the words that gave it.

``` r

r <- paste(
  "<h1>Director's Report - Case # 23-OFD-001</h1>",
  "<p>On January 6, 2023, the Barrie Police Service contacted the SIU.",
  "In the night, a 34-year-old man was injured.</p>",
  "<p>Number of SIU Investigators assigned: 3</p>",
  "<p>WO #1 Interviewed</p><p>WO #2 Interviewed</p>",
  "<p>Joseph Martino</p><p>Director</p>"
)
p <- ovrpar(r)
p[, c("case_number", "police_service", "date_siu_notified_iso",
      "siu_investigators", "number_of_witness_officials",
      "age_affected", "directors_name")]
#>   case_number        police_service date_siu_notified_iso siu_investigators
#> 1  23-OFD-001 Barrie Police Service            2023-01-06                 3
#>   number_of_witness_officials age_affected directors_name
#> 1                           2           34 Joseph Martino
```

### The number of subject officials in an oversight report

[`ovrsoc()`](https://rootcoder007.github.io/crimlab/reference/ovrsoc.md):
Counts the subject officials of each report, the officers whose conduct
the oversight body investigated, and says which rule gave the count and
on what words, so that the number can be checked against the report. Use
it where a report has no roster
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
can read, or to check a count coded by hand.

``` r

ovrsoc(c("Subject Officials\nSO #1 Interviewed\nSO #2 Declined",
         "Two subject officials were designated.",
         "Witness Officials\nWO #1\nWO #2",
         "No officers are named here."))
#>   count rule                                      reason
#> 1     2    1 the roster under the heading: highest SO #2
#> 2     2    3           a plural: 'Two subject officials'
#> 3     0    5               witness officials only: WO #2
#> 4    NA    6                                  unresolved
```

### Keyword indicators in oversight reports

[`ovrkwd()`](https://rootcoder007.github.io/crimlab/reference/ovrkwd.md):
Marks each report that mentions any word of each keyword group: the
signals of mental health and of race that analyses of oversight reports
tally, or any groups of one’s own. A mention is a signal to read the
report, not a finding: a report may name a condition only to rule it
out.

``` r

x <- c("The man had a history of schizophrenia; a crisis team came.",
       "An Indigenous woman was arrested.",
       "Nothing of either kind.")
k <- ovrkwd(x)
k
#>   mental_health  race        terms
#> 1          TRUE FALSE schizophren*
#> 2         FALSE  TRUE   Indigenous
#> 3         FALSE FALSE
colSums(k[c("mental_health", "race")])
#> mental_health          race 
#>             1             1
ovrkwd(x, list(force = c("taser", "conducted energy weapon", "baton")))
#>   force terms
#> 1 FALSE      
#> 2 FALSE      
#> 3 FALSE
```

### Check a coded table of oversight reports

[`ovrchk()`](https://rootcoder007.github.io/crimlab/reference/ovrchk.md):
Flags the cells of a table coded from oversight reports (by
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md),
by hand, or by any other means) that are not of the form their field
calls for, so that a parsing slip or a typing error is found before the
table is analysed. Nothing is changed.

``` r

d <- data.frame(case_number = c("23-OFD-001", "23-OFD-1", NA),
                date_of_incident_iso = c("2023-01-05", "2023-02-30", ""),
                number_of_subject_officials = c(1, 2.5, NA),
                charges_recommended = c(FALSE, NA, TRUE))
ovrchk(d, shape = c(case_number = "99-AAA-999|99-AA-999"))
#>   row issues
#> 1   1      0
#> 2   2      3
#> 3   3      0
#>                                                                                 what
#> 1                                                                                   
#> 2 date_of_incident_iso: date; number_of_subject_officials: count; case_number: shape
#> 3
```

## Open data

### Tables of the open data service

[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
[`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md):
[`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
lists the tables of the project’s open data service and
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
loads one by its key, as the service serves it at the time of the call.
Everything about a table (its address, rows, columns and SHA-256) is
read from the service’s manifest at run time, so a table that its
publisher has replaced is loaded as it is now, with no new release of
crimlab.

``` r

# offline: a mirror of one table in a temporary folder, read through a
# file:// address, with the cache in the temporary folder too (the
# guard: a file:// address of a Windows path is not tried here)
if (.Platform$OS.type != "windows") {
  m <- file.path(tempdir(), "odmirror")
  dir.create(file.path(m, "demo"), recursive = TRUE)
  f <- file.path(m, "demo", "cases.csv.gz")
  con <- gzfile(f, "w")
  writeLines(c("id,n", "007,3", "012,5"), con)
  close(con)
  sha <- srcget(paste0("file://", f), tempfile())$sha256
  writeLines(paste0('{"datasets": [{"key": "demo/cases", "db": "demo", ',
                    '"table": "cases", "rows": 2, "sha256": "', sha,
                    '", "columns": ["id", "n"]}]}'),
             file.path(m, "manifest.json"))
  old <- Sys.getenv("R_USER_CACHE_DIR", NA)
  Sys.setenv(R_USER_CACHE_DIR = tempdir())
  odls(paste0("file://", m))
  x <- odtab("demo/cases", base = paste0("file://", m))
  str(x) # "007" stays text; n is integer
  if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR") else
    Sys.setenv(R_USER_CACHE_DIR = old)
}
#> 'data.frame':    2 obs. of  2 variables:
#>  $ id: chr  "007" "012"
#>  $ n : int  3 5
# the project's service: needs the internet (offline: a message, NULL)
tabs <- odls()
if (!is.null(tabs)) {
  print(head(tabs[, c("key", "rows")]))
  x <- odtab(tabs$key[!is.na(tabs$sha256)][1L])
  str(x)
}
#>                                   key   rows
#> 1       a2aj_onca/onca_decisions_meta  24204
#> 2 aha_hospital_beds/aha_hospital_beds   2613
#> 3               austin_311/austin_311 200000
#> 4   austin_bikeshare/austin_bikeshare 100000
#> 5           austin_crime/austin_crime 100000
#> 6           austin_waste/austin_waste 100000
#> 'data.frame':    24204 obs. of  15 variables:
#>  $ citation          : chr  "2024 ONCA 4" "2017 ONCA 899" "2017 ONCA 908" "2017 ONCA 889" ...
#>  $ name              : chr  "R. v. Drake" "Crawford v. Mori" "R. v. Budimirovic" "Fenwick v. Concierge Auctions, ULC" ...
#>  $ date              : chr  "2024-01-02" "2017-11-22" "2017-11-24" "2017-11-21" ...
#>  $ docket            : chr  "C69227" "C63888" "C61797, M48509" "C63800" ...
#>  $ subject           : chr  "Criminal" "Civil" "Criminal" "Civil" ...
#>  $ panel_judges      : chr  "van Rensburg, Katherine; George, Jonathon C.; Favreau, Lise G." "Sharpe, Robert J.; Epstein, Gloria Jean; van Rensburg, Katherine" "Watt, David; Hourigan, C. William; Miller, Bradley" "Doherty, David H.; LaForme, Harry Smith; Paciocco, David M." ...
#>  $ n_panel           : int  3 3 3 3 3 3 3 3 3 3 ...
#>  $ trial_judge       : chr  "Heather McArthur" "M. McKelvey" NA "Anne M. Mullins" ...
#>  $ lower_court       : chr  "Superior Court of Justice" "Superior Court of Justice" NA "Superior Court of Justice" ...
#>  $ appeal_from       : chr  "sentence" NA NA NA ...
#>  $ outcome           : chr  "dismissed" "dismissed" NA "allowed" ...
#>  $ n_cases_cited     : int  3 0 0 5 5 0 0 0 1 1 ...
#>  $ citing_cases_count: int  1 0 1 0 1 0 0 0 0 2 ...
#>  $ url               : chr  "https://coadecisions.ontariocourts.ca/coa/coa/en/item/21988/index.do" "https://coadecisions.ontariocourts.ca/coa/coa/en/item/16261/index.do" "https://coadecisions.ontariocourts.ca/coa/coa/en/item/16260/index.do" "https://coadecisions.ontariocourts.ca/coa/coa/en/item/16259/index.do" ...
#>  $ on_appeal_from    : chr  "the sentence imposed on July 3, 2020 by Justice Heather McArthur of the Superior Court of Justice, with reasons"| __truncated__ "the order of Justice M. McKelvey of the Superior Court of Justice, dated May 15, 2017." NA "the judgment of Justice Anne M. Mullins of the Superior Court of Justice, dated April 25, 2017, with reasons re"| __truncated__ ...
```

### The tables of the data service about Indigenous peoples

[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md):
Lists the tables of the project’s open data service drawn from
Statistics Canada’s tables on Indigenous peoples and from the 2021
Census Indigenous Population Profile, with their descriptions, sizes and
licences, optionally those whose description matches a pattern.
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
loads one by its key.

``` r

# needs the internet
t <- indtabs("mental health")
t[, c("key", "rows")]
#>                               key    rows
#> 1 statcan_indigenous/tbl_41100011   38016
#> 2 statcan_indigenous/tbl_41100021  117936
#> 3 statcan_indigenous/tbl_41100067   84084
#> 4 statcan_indigenous/tbl_41100080 2675400
try(indtabs(pat = ""))
#> Error : indtabs: `pat` must be one non-empty string.
```

### Statistics Canada tables on Indigenous peoples, by subject

[`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md):
The tables of the project’s open data service that hold what is most
often asked for about First Nations people, Metis and Inuit: health
indicators, perceived mental health, wellbeing, suicidal thoughts, the
census counts of population and of households, life expectancy and
infant mortality.
[`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md)
finds the tables of one subject among those
[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
lists, and with `load = TRUE` loads the first.

``` r

# needs the internet
indiex("mentalhealth")[, c("key", "rows")]
#>                               key    rows
#> 1 statcan_indigenous/tbl_41100011   38016
#> 2 statcan_indigenous/tbl_41100021  117936
#> 3 statcan_indigenous/tbl_41100067   84084
#> 4 statcan_indigenous/tbl_41100080 2675400
x <- indiex("lifeexp", load = TRUE)
try(indiex("weather"))
#> Error : indiex: `name` must be one of "health", "mentalhealth", "wellbeing", "suicide", "censuspop", "censushh", "lifeexp", "infantmort", not "weather".
```

### Open data from the publisher’s portal

[`ckanres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md),
[`ckanls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md),
[`socres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md),
[`arcres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
and others: Police services, courts and corrections ministries publish
through a few kinds of portal. These functions ask a portal where a
dataset’s files are now, and download one.
[`ckanres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
lists the files of a CKAN dataset and
[`ckanls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
searches a CKAN portal;
[`socres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
describes a Socrata dataset and gives the address of its CSV export;
[`arcres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
describes an ArcGIS feature layer and gives the address of a query for
its rows;
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
downloads an address to a file and returns its size and SHA-256, to be
recorded with the analysis;
[`scres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
gives the address of a Statistics Canada table.
[`srcls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
lists sources the package knows by a short key (see Details), and
[`srcurl()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
resolves one of them.

``` r

srcls()[, c("key", "publisher", "kind")]
#>                    key                                   publisher    kind
#> 1              tps-mci                      Toronto Police Service  arcgis
#> 2        tps-homicides                      Toronto Police Service  arcgis
#> 3        tps-shootings                      Toronto Police Service  arcgis
#> 4            tps-rates                      Toronto Police Service  arcgis
#> 5              tps-uof                      Toronto Police Service  arcgis
#> 6          tps-arrests                      Toronto Police Service  arcgis
#> 7              tps-mha                      Toronto Police Service  arcgis
#> 8   toronto-asr-crimes                             City of Toronto    ckan
#> 9  toronto-asr-arrests                             City of Toronto    ckan
#> 10     montreal-crimes                           Ville de Montreal    ckan
#> 11         siu-reports      Special Investigations Unit of Ontario    page
#> 12           vpd-crime                 Vancouver Police Department    page
#> 13        ontario-jahn   Ontario Ministry of the Solicitor General    ckan
#> 14         ontario-uof   Ontario Ministry of the Solicitor General    ckan
#> 15 ontario-supervision   Ontario Ministry of the Solicitor General    ckan
#> 16       statcan-crime                           Statistics Canada statcan
#> 17         statcan-csi                           Statistics Canada statcan
#> 18    statcan-homicide                           Statistics Canada statcan
#> 19        statcan-hate                           Statistics Canada statcan
#> 20      statcan-courts                           Statistics Canada statcan
#> 21  statcan-admissions                           Statistics Canada statcan
#> 22     statcan-custody                           Statistics Canada statcan
#> 23     nypd-complaints             New York City Police Department socrata
#> 24 nypd-complaints-ytd             New York City Police Department socrata
#> 25        nypd-arrests             New York City Police Department socrata
#> 26    nypd-arrests-ytd             New York City Police Department socrata
#> 27           nypd-hate             New York City Police Department socrata
#> 28          cpd-crimes                   Chicago Police Department socrata
#> 29         cpd-arrests                   Chicago Police Department socrata
#> 30         lapd-crimes               Los Angeles Police Department socrata
#> 31             fbi-cde             Federal Bureau of Investigation    page
#> 32            bjs-ncvs                Bureau of Justice Statistics    page
#> 33           uk-police                Home Office (data.police.uk)     url
#> 34      eurostat-crime                                    Eurostat     url
#> 35          nsw-bocsar NSW Bureau of Crime Statistics and Research    page
#> 36       portal-canada                        Government of Canada    ckan
#> 37      portal-ontario                       Government of Ontario    ckan
#> 38      portal-toronto                             City of Toronto    ckan
#> 39     portal-montreal                           Ville de Montreal    ckan
#> 40           portal-uk            Government of the United Kingdom    ckan
#> 41    portal-australia                       Australian Government    ckan
# needs the internet
f <- ckanres("https://data.ontario.ca",
             "jahn-settlement-data-inmates-ontario")
head(f[, c("name", "format", "modified")])
#>                                                                                name
#> 1                                        Restrictive Confinement – Detailed Dataset
#> 2                                                    Segregation – Detailed Dataset
#> 3                                                 Segregation – Detailed Total Days
#> 4                     Segregation Placements - Alerts and Hold Flags by Institution
#> 5 Segregation Placements - Maximum, Median and Mode Consecutive Durations by Region
#> 6                   Segregation Placements - Distribution of Placements by Duration
#>   format                   modified
#> 1    CSV 2026-10-30T17:22:27.205798
#> 2    CSV 2026-10-30T17:45:42.547583
#> 3    CSV 2026-10-30T17:38:25.388816
#> 4    CSV 2026-10-30T17:42:15.152471
#> 5    CSV 2026-10-30T17:49:54.476133
#> 6    CSV 2026-10-30T17:54:19.059821
s <- socres("data.cityofchicago.org", "dpt3-jri9")
s$columns
#>  [1] "CB_NO"                  "CASE NUMBER"            "ARREST DATE"           
#>  [4] "RACE"                   "CHARGE 1 STATUTE"       "CHARGE 1 DESCRIPTION"  
#>  [7] "CHARGE 1 TYPE"          "CHARGE 1 CLASS"         "CHARGE 2 STATUTE"      
#> [10] "CHARGE 2 DESCRIPTION"   "CHARGE 2 TYPE"          "CHARGE 2 CLASS"        
#> [13] "CHARGE 3 STATUTE"       "CHARGE 3 DESCRIPTION"   "CHARGE 3 TYPE"         
#> [16] "CHARGE 3 CLASS"         "CHARGE 4 STATUTE"       "CHARGE 4 DESCRIPTION"  
#> [19] "CHARGE 4 TYPE"          "CHARGE 4 CLASS"         "CHARGES STATUTE"       
#> [22] "CHARGES DESCRIPTION"    "CHARGES TYPE"           "CHARGES CLASS"         
#> [25] "Boundaries - ZIP Codes" "Community Areas"        "Zip Codes"             
#> [28] "Census Tracts"          "Wards"
g <- srcget(srcurl("tps-homicides"), tempfile(fileext = ".geojson"))
g$sha256
#> [1] "99cc7ca698f8281f7f493322776c3d98057c2f1b3d0450afc56f20770863324e"
scres("35-10-0177-01")
#> [1] "https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"
try(srcurl("nowhere"))
#> Error : srcurl: `nowhere` is not a key of srcls().
```

### Fetch one police oversight report

[`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md):
Downloads a director’s report of Ontario’s Special Investigations Unit
by its report number, as the page the Unit serves, to a file.
[`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md)
then gives its text and
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
codes it into fields.

``` r

# needs the internet
f <- ovrget(1234, tempfile(fileext = ".html"))
if (!is.null(f)) substr(ovrtxt(readLines(f$path, warn = FALSE)), 1, 200)
#>   [1] ""                                                                                                                                                                                                                      
#>   [2] ""                                                                                                                                                                                                                      
#>   [3] ""                                                                                                                                                                                                                      
#>   [4] ""                                                                                                                                                                                                                      
#>   [5] ""                                                                                                                                                                                                                      
#>   [6] ""                                                                                                                                                                                                                      
#>   [7] ""                                                                                                                                                                                                                      
#>   [8] ""                                                                                                                                                                                                                      
#>   [9] ""                                                                                                                                                                                                                      
#>  [10] ""                                                                                                                                                                                                                      
#>  [11] ""                                                                                                                                                                                                                      
#>  [12] ""                                                                                                                                                                                                                      
#>  [13] "Special Investigations Unit -- Director's Report Details, Case Number: 21-OSA-009"                                                                                                                                     
#>  [14] ""                                                                                                                                                                                                                      
#>  [15] ""                                                                                                                                                                                                                      
#>  [16] ""                                                                                                                                                                                                                      
#>  [17] ""                                                                                                                                                                                                                      
#>  [18] ""                                                                                                                                                                                                                      
#>  [19] ""                                                                                                                                                                                                                      
#>  [20] ""                                                                                                                                                                                                                      
#>  [21] ""                                                                                                                                                                                                                      
#>  [22] ""                                                                                                                                                                                                                      
#>  [23] ""                                                                                                                                                                                                                      
#>  [24] ""                                                                                                                                                                                                                      
#>  [25] ""                                                                                                                                                                                                                      
#>  [26] ""                                                                                                                                                                                                                      
#>  [27] ""                                                                                                                                                                                                                      
#>  [28] ""                                                                                                                                                                                                                      
#>  [29] ""                                                                                                                                                                                                                      
#>  [30] ""                                                                                                                                                                                                                      
#>  [31] ""                                                                                                                                                                                                                      
#>  [32] ""                                                                                                                                                                                                                      
#>  [33] ""                                                                                                                                                                                                                      
#>  [34] ""                                                                                                                                                                                                                      
#>  [35] ""                                                                                                                                                                                                                      
#>  [36] ""                                                                                                                                                                                                                      
#>  [37] ""                                                                                                                                                                                                                      
#>  [38] ""                                                                                                                                                                                                                      
#>  [39] ""                                                                                                                                                                                                                      
#>  [40] ""                                                                                                                                                                                                                      
#>  [41] ""                                                                                                                                                                                                                      
#>  [42] ""                                                                                                                                                                                                                      
#>  [43] ""                                                                                                                                                                                                                      
#>  [44] ""                                                                                                                                                                                                                      
#>  [45] ""                                                                                                                                                                                                                      
#>  [46] ""                                                                                                                                                                                                                      
#>  [47] ""                                                                                                                                                                                                                      
#>  [48] ""                                                                                                                                                                                                                      
#>  [49] ""                                                                                                                                                                                                                      
#>  [50] ""                                                                                                                                                                                                                      
#>  [51] ""                                                                                                                                                                                                                      
#>  [52] ""                                                                                                                                                                                                                      
#>  [53] ""                                                                                                                                                                                                                      
#>  [54] ""                                                                                                                                                                                                                      
#>  [55] ""                                                                                                                                                                                                                      
#>  [56] ""                                                                                                                                                                                                                      
#>  [57] ""                                                                                                                                                                                                                      
#>  [58] ""                                                                                                                                                                                                                      
#>  [59] ""                                                                                                                                                                                                                      
#>  [60] ""                                                                                                                                                                                                                      
#>  [61] ""                                                                                                                                                                                                                      
#>  [62] ""                                                                                                                                                                                                                      
#>  [63] ""                                                                                                                                                                                                                      
#>  [64] ".siu-content h3 {"                                                                                                                                                                                                     
#>  [65] "margin-top: 2rem;"                                                                                                                                                                                                     
#>  [66] "}"                                                                                                                                                                                                                     
#>  [67] ".siu-content blockquote {"                                                                                                                                                                                             
#>  [68] "border: none;"                                                                                                                                                                                                         
#>  [69] "}"                                                                                                                                                                                                                     
#>  [70] ""                                                                                                                                                                                                                      
#>  [71] ".siu-content img {"                                                                                                                                                                                                    
#>  [72] "/*width:100%;*/"                                                                                                                                                                                                       
#>  [73] "max-width:680px;"                                                                                                                                                                                                      
#>  [74] "}"                                                                                                                                                                                                                     
#>  [75] ""                                                                                                                                                                                                                      
#>  [76] ""                                                                                                                                                                                                                      
#>  [77] ""                                                                                                                                                                                                                      
#>  [78] ""                                                                                                                                                                                                                      
#>  [79] ""                                                                                                                                                                                                                      
#>  [80] ""                                                                                                                                                                                                                      
#>  [81] ""                                                                                                                                                                                                                      
#>  [82] ""                                                                                                                                                                                                                      
#>  [83] ""                                                                                                                                                                                                                      
#>  [84] ""                                                                                                                                                                                                                      
#>  [85] ""                                                                                                                                                                                                                      
#>  [86] ""                                                                                                                                                                                                                      
#>  [87] ""                                                                                                                                                                                                                      
#>  [88] ""                                                                                                                                                                                                                      
#>  [89] ""                                                                                                                                                                                                                      
#>  [90] ""                                                                                                                                                                                                                      
#>  [91] ""                                                                                                                                                                                                                      
#>  [92] ""                                                                                                                                                                                                                      
#>  [93] ""                                                                                                                                                                                                                      
#>  [94] ""                                                                                                                                                                                                                      
#>  [95] ""                                                                                                                                                                                                                      
#>  [96] "Careers"                                                                                                                                                                                                               
#>  [97] ""                                                                                                                                                                                                                      
#>  [98] ""                                                                                                                                                                                                                      
#>  [99] ""                                                                                                                                                                                                                      
#> [100] "FAQs"                                                                                                                                                                                                                  
#> [101] ""                                                                                                                                                                                                                      
#> [102] "-->"                                                                                                                                                                                                                   
#> [103] ""                                                                                                                                                                                                                      
#> [104] "Sitemap"                                                                                                                                                                                                               
#> [105] ""                                                                                                                                                                                                                      
#> [106] ""                                                                                                                                                                                                                      
#> [107] ""                                                                                                                                                                                                                      
#> [108] "Français"                                                                                                                                                                                                              
#> [109] ""                                                                                                                                                                                                                      
#> [110] ""                                                                                                                                                                                                                      
#> [111] ""                                                                                                                                                                                                                      
#> [112] ""                                                                                                                                                                                                                      
#> [113] ""                                                                                                                                                                                                                      
#> [114] ""                                                                                                                                                                                                                      
#> [115] ""                                                                                                                                                                                                                      
#> [116] ""                                                                                                                                                                                                                      
#> [117] ""                                                                                                                                                                                                                      
#> [118] ""                                                                                                                                                                                                                      
#> [119] "1.800.787.8529"                                                                                                                                                                                                        
#> [120] ""                                                                                                                                                                                                                      
#> [121] ""                                                                                                                                                                                                                      
#> [122] ""                                                                                                                                                                                                                      
#> [123] ""                                                                                                                                                                                                                      
#> [124] ""                                                                                                                                                                                                                      
#> [125] ""                                                                                                                                                                                                                      
#> [126] ""                                                                                                                                                                                                                      
#> [127] ""                                                                                                                                                                                                                      
#> [128] ""                                                                                                                                                                                                                      
#> [129] ""                                                                                                                                                                                                                      
#> [130] ""                                                                                                                                                                                                                      
#> [131] ""                                                                                                                                                                                                                      
#> [132] ""                                                                                                                                                                                                                      
#> [133] ""                                                                                                                                                                                                                      
#> [134] ""                                                                                                                                                                                                                      
#> [135] ""                                                                                                                                                                                                                      
#> [136] ""                                                                                                                                                                                                                      
#> [137] ""                                                                                                                                                                                                                      
#> [138] ""                                                                                                                                                                                                                      
#> [139] ""                                                                                                                                                                                                                      
#> [140] ""                                                                                                                                                                                                                      
#> [141] ""                                                                                                                                                                                                                      
#> [142] ""                                                                                                                                                                                                                      
#> [143] ""                                                                                                                                                                                                                      
#> [144] ""                                                                                                                                                                                                                      
#> [145] ""                                                                                                                                                                                                                      
#> [146] ""                                                                                                                                                                                                                      
#> [147] ""                                                                                                                                                                                                                      
#> [148] ""                                                                                                                                                                                                                      
#> [149] "Home"                                                                                                                                                                                                                  
#> [150] ""                                                                                                                                                                                                                      
#> [151] ""                                                                                                                                                                                                                      
#> [152] "-->"                                                                                                                                                                                                                   
#> [153] ""                                                                                                                                                                                                                      
#> [154] ""                                                                                                                                                                                                                      
#> [155] "The Unit"                                                                                                                                                                                                              
#> [156] ""                                                                                                                                                                                                                      
#> [157] ""                                                                                                                                                                                                                      
#> [158] "The Unit\n\nWhat We Can Investigate\n\nInvestigative Process\n\nOur Staff\n\nSIU General and Operational Policies\n\nLegislation\n\nShaping Civilian Oversight"                                                        
#> [159] ""                                                                                                                                                                                                                      
#> [160] ""                                                                                                                                                                                                                      
#> [161] ""                                                                                                                                                                                                                      
#> [162] ""                                                                                                                                                                                                                      
#> [163] "Media Centre"                                                                                                                                                                                                          
#> [164] ""                                                                                                                                                                                                                      
#> [165] ""                                                                                                                                                                                                                      
#> [166] "Media Centre\n\nNews Releases\n\nStatus of SIU Cases\n\nBreakdown of Occurrences\n\nSIU on X\n\nEmail Alerts - News Releases\n\nMedia Contact\n\nAccess to Information\n\nFAQs\n\nCase Numbers"                        
#> [167] ""                                                                                                                                                                                                                      
#> [168] ""                                                                                                                                                                                                                      
#> [169] ""                                                                                                                                                                                                                      
#> [170] ""                                                                                                                                                                                                                      
#> [171] "Public Reports"                                                                                                                                                                                                        
#> [172] ""                                                                                                                                                                                                                      
#> [173] ""                                                                                                                                                                                                                      
#> [174] "Public Reports\n\nDirector's Reports\n\nSIU Annual Report 2025-2026\n\nAnalysis of Special Investigations Unit Race-Based Data\n\nThe SIU and Race-based Data Collection, Backgrounder\n\nSIU Director’s Expense R"    
#> [175] ""                                                                                                                                                                                                                      
#> [176] ""                                                                                                                                                                                                                      
#> [177] ""                                                                                                                                                                                                                      
#> [178] ""                                                                                                                                                                                                                      
#> [179] ""                                                                                                                                                                                                                      
#> [180] "Programs and Services"                                                                                                                                                                                                 
#> [181] ""                                                                                                                                                                                                                      
#> [182] ""                                                                                                                                                                                                                      
#> [183] "Programs and Services\n\nAffected Persons Program\n\nOutreach Program\n\nDirector's Resource Committee\n\nFirst Nations, Inuit and Métis Liaison Program\n\nRace-Based Data Collection\n\nAccessibility"               
#> [184] ""                                                                                                                                                                                                                      
#> [185] ""                                                                                                                                                                                                                      
#> [186] ""                                                                                                                                                                                                                      
#> [187] ""                                                                                                                                                                                                                      
#> [188] ""                                                                                                                                                                                                                      
#> [189] ""                                                                                                                                                                                                                      
#> [190] ""                                                                                                                                                                                                                      
#> [191] "Careers"                                                                                                                                                                                                               
#> [192] ""                                                                                                                                                                                                                      
#> [193] ""                                                                                                                                                                                                                      
#> [194] ""                                                                                                                                                                                                                      
#> [195] ""                                                                                                                                                                                                                      
#> [196] ""                                                                                                                                                                                                                      
#> [197] ""                                                                                                                                                                                                                      
#> [198] ""                                                                                                                                                                                                                      
#> [199] "Contact Us"                                                                                                                                                                                                            
#> [200] ""                                                                                                                                                                                                                      
#> [201] ""                                                                                                                                                                                                                      
#> [202] "I Have Been Seriously Injured\n\nI've Witnessed an Incident\n\nSIU Outreach Request\n\nContact Us\n\nVideo/Photo Uploads\n\nUseful Links"                                                                              
#> [203] ""                                                                                                                                                                                                                      
#> [204] ""                                                                                                                                                                                                                      
#> [205] ""                                                                                                                                                                                                                      
#> [206] ""                                                                                                                                                                                                                      
#> [207] ""                                                                                                                                                                                                                      
#> [208] ""                                                                                                                                                                                                                      
#> [209] ""                                                                                                                                                                                                                      
#> [210] ""                                                                                                                                                                                                                      
#> [211] ""                                                                                                                                                                                                                      
#> [212] ""                                                                                                                                                                                                                      
#> [213] ""                                                                                                                                                                                                                      
#> [214] ""                                                                                                                                                                                                                      
#> [215] ""                                                                                                                                                                                                                      
#> [216] ""                                                                                                                                                                                                                      
#> [217] ""                                                                                                                                                                                                                      
#> [218] ""                                                                                                                                                                                                                      
#> [219] ""                                                                                                                                                                                                                      
#> [220] ""                                                                                                                                                                                                                      
#> [221] ""                                                                                                                                                                                                                      
#> [222] ""                                                                                                                                                                                                                      
#> [223] ""                                                                                                                                                                                                                      
#> [224] ""                                                                                                                                                                                                                      
#> [225] ""                                                                                                                                                                                                                      
#> [226] ""                                                                                                                                                                                                                      
#> [227] ""                                                                                                                                                                                                                      
#> [228] ""                                                                                                                                                                                                                      
#> [229] ""                                                                                                                                                                                                                      
#> [230] ""                                                                                                                                                                                                                      
#> [231] ""                                                                                                                                                                                                                      
#> [232] ""                                                                                                                                                                                                                      
#> [233] ""                                                                                                                                                                                                                      
#> [234] ""                                                                                                                                                                                                                      
#> [235] ""                                                                                                                                                                                                                      
#> [236] ""                                                                                                                                                                                                                      
#> [237] ""                                                                                                                                                                                                                      
#> [238] ""                                                                                                                                                                                                                      
#> [239] ""                                                                                                                                                                                                                      
#> [240] ""                                                                                                                                                                                                                      
#> [241] ""                                                                                                                                                                                                                      
#> [242] ""                                                                                                                                                                                                                      
#> [243] ""                                                                                                                                                                                                                      
#> [244] ""                                                                                                                                                                                                                      
#> [245] ""                                                                                                                                                                                                                      
#> [246] ""                                                                                                                                                                                                                      
#> [247] ""                                                                                                                                                                                                                      
#> [248] "Home"                                                                                                                                                                                                                  
#> [249] "Public Reports"                                                                                                                                                                                                        
#> [250] ""                                                                                                                                                                                                                      
#> [251] ""                                                                                                                                                                                                                      
#> [252] ""                                                                                                                                                                                                                      
#> [253] ""                                                                                                                                                                                                                      
#> [254] ""                                                                                                                                                                                                                      
#> [255] ""                                                                                                                                                                                                                      
#> [256] "Director's Report Details"                                                                                                                                                                                             
#> [257] ""                                                                                                                                                                                                                      
#> [258] ""                                                                                                                                                                                                                      
#> [259] ""                                                                                                                                                                                                                      
#> [260] ""                                                                                                                                                                                                                      
#> [261] ""                                                                                                                                                                                                                      
#> [262] ""                                                                                                                                                                                                                      
#> [263] ""                                                                                                                                                                                                                      
#> [264] ""                                                                                                                                                                                                                      
#> [265] ""                                                                                                                                                                                                                      
#> [266] ""                                                                                                                                                                                                                      
#> [267] ""                                                                                                                                                                                                                      
#> [268] ""                                                                                                                                                                                                                      
#> [269] "Public Reports"                                                                                                                                                                                                        
#> [270] ""                                                                                                                                                                                                                      
#> [271] ""                                                                                                                                                                                                                      
#> [272] "Public Reports"                                                                                                                                                                                                        
#> [273] "Director's Reports"                                                                                                                                                                                                    
#> [274] "SIU Annual Report 2025-2026"                                                                                                                                                                                           
#> [275] "Analysis of Special Investigations Unit Race-Based Data"                                                                                                                                                               
#> [276] "The SIU and Race-based Data Collection, Backgrounder"                                                                                                                                                                  
#> [277] "SIU Director’s Expense Report"                                                                                                                                                                                         
#> [278] "Brochures"                                                                                                                                                                                                             
#> [279] "2026/27 – 2028/29 Special Investigations Unit Business Plan"                                                                                                                                                           
#> [280] "Accessibility Multi-Year Plan"                                                                                                                                                                                         
#> [281] "SIU-MAG Memorandum of Understanding"                                                                                                                                                                                   
#> [282] ""                                                                                                                                                                                                                      
#> [283] ""                                                                                                                                                                                                                      
#> [284] ""                                                                                                                                                                                                                      
#> [285] ""                                                                                                                                                                                                                      
#> [286] ""                                                                                                                                                                                                                      
#> [287] ""                                                                                                                                                                                                                      
#> [288] ""                                                                                                                                                                                                                      
#> [289] ""                                                                                                                                                                                                                      
#> [290] ""                                                                                                                                                                                                                      
#> [291] ""                                                                                                                                                                                                                      
#> [292] ""                                                                                                                                                                                                                      
#> [293] "SIU Director’s Report - Case # 21-OSA-009"                                                                                                                                                                             
#> [294] ""                                                                                                                                                                                                                      
#> [295] ""                                                                                                                                                                                                                      
#> [296] ""                                                                                                                                                                                                                      
#> [297] ""                                                                                                                                                                                                                      
#> [298] ""                                                                                                                                                                                                                      
#> [299] "Warning:"                                                                                                                                                                                                              
#> [300] "This page contains graphic content that can shock, offend and upset."                                                                                                                                                  
#> [301] ""                                                                                                                                                                                                                      
#> [302] ""                                                                                                                                                                                                                      
#> [303] ""                                                                                                                                                                                                                      
#> [304] ""                                                                                                                                                                                                                      
#> [305] "EXPLANATION FOR INSTANCES WHEN SEXUAL ASSAULT DIRECTOR’S REPORTS ARE PUBLISHED"                                                                                                                                        
#> [306] ""                                                                                                                                                                                                                      
#> [307] ""                                                                                                                                                                                                                      
#> [308] "Under the Special Investigations Unit Act, 2019 , the Director may exercise a discretion to not publish a Director’s Report dealing with the reported sexual assault of a person (hereinafter referred t"              
#> [309] ""                                                                                                                                                                                                                      
#> [310] "In the absence of consent from the Complainant, it is the SIU’s policy to not publish the Director’s Report because of a concern that the release of information related to reported sexual assaults may"              
#> [311] ""                                                                                                                                                                                                                      
#> [312] "Upon consultation with the Complainant in this case, the Director has decided to publish the report as the Complainant has consented to its publication."                                                              
#> [313] ""                                                                                                                                                                                                                      
#> [314] ""                                                                                                                                                                                                                      
#> [315] ""                                                                                                                                                                                                                      
#> [316] ""                                                                                                                                                                                                                      
#> [317] ""                                                                                                                                                                                                                      
#> [318] ""                                                                                                                                                                                                                      
#> [319] ""                                                                                                                                                                                                                      
#> [320] "Contents:"                                                                                                                                                                                                             
#> [321] "Mandat de l’UES\n\nRestrictions concernant la divulgation de renseignements\n\nExercice du mandat\n\nL’enquête\n\nÉléments de preuve\n\nDescription de l’incident\n\nDispositions législatives pertinentes\n\nAnalyse "
#> [322] ""                                                                                                                                                                                                                      
#> [323] "News Releases for this Case:\n\nAucun motif d’accusation dans une affaire d’allégation d’agression sexuelle impliquant un agent du Service de police de Barrie"                                                        
#> [324] "English:\n\nDirector's Report for Case # 21-OSA-009."                                                                                                                                                                  
#> [325] ""                                                                                                                                                                                                                      
#> [326] ""                                                                                                                                                                                                                      
#> [327] ""                                                                                                                                                                                                                      
#> [328] ""                                                                                                                                                                                                                      
#> [329] ""                                                                                                                                                                                                                      
#> [330] ""                                                                                                                                                                                                                      
#> [331] "Mandat de l’UES"                                                                                                                                                                                                       
#> [332] ""                                                                                                                                                                                                                      
#> [333] "L'Unité des enquêtes spéciales (« l' UES » ou « l'Unité ») est un organisme civil d'exécution de la loi qui enquête sur les incidents mettant en cause un agent et impliquant un décès, une blessure gra"              
#> [334] ""                                                                                                                                                                                                                      
#> [335] ""                                                                                                                                                                                                                      
#> [336] ""                                                                                                                                                                                                                      
#> [337] ""                                                                                                                                                                                                                      
#> [338] ""                                                                                                                                                                                                                      
#> [339] "Restrictions concernant la divulgation de renseignements"                                                                                                                                                              
#> [340] ""                                                                                                                                                                                                                      
#> [341] ""                                                                                                                                                                                                                      
#> [342] "Loi de 2019 sur l'Unité des enquêtes spéciales\nEn vertu de l'article 34, certains renseignements peuvent être omis de ce rapport, notamment :"                                                                        
#> [343] ""                                                                                                                                                                                                                      
#> [344] "le nom d'un agent impliqué, d'un agent témoin, d'un témoin civil ou d'une personne concernée, ainsi que tout renseignement permettant d'identifier ces personnes;"                                                     
#> [345] "des renseignements qui pourraient amener à ce que l'identité d'une personne ayant signalé avoir été agressée sexuellement soit révélée dans le contexte de l'agression sexuelle;"                                      
#> [346] "des renseignements qui, de l'avis du directeur de l' UES , peuvent présenter un risque de préjudice grave pour une personne;"                                                                                          
#> [347] "des renseignements qui divulguent des techniques ou méthodes d'enquête;"                                                                                                                                               
#> [348] "des renseignements dont la diffusion est interdite ou restreinte par la loi;"                                                                                                                                          
#> [349] "des renseignements pour lesquels la protection de la vie privée d'une personne obtenue grâce à leur non-publication l'emporte clairement sur l'intérêt public de les publier."                                         
#> [350] "Loi sur l'accès à l'information et la protection de la vie privée\nEn vertu de l'article 14 (article relatif à l' exécution de la loi ), certains renseignements peuvent être omis de ce rapport, notamme"             
#> [351] ""                                                                                                                                                                                                                      
#> [352] ""                                                                                                                                                                                                                      
#> [353] "des renseignements qui révèlent des techniques ou méthodes d'enquête confidentielles utilisées par des organismes chargés de l'exécution de la loi;"                                                                   
#> [354] "des renseignements dont on pourrait raisonnablement s'attendre à ce que leur divulgation ait pour effet de faire obstacle à une question qui concerne l'exécution de la loi ou à une enquête menée préal"              
#> [355] ""                                                                                                                                                                                                                      
#> [356] ""                                                                                                                                                                                                                      
#> [357] "les noms de personnes, y compris des témoins civils et des agents impliqués et témoins;"                                                                                                                               
#> [358] "des renseignements sur le lieu de l'incident;"                                                                                                                                                                         
#> [359] "les déclarations des témoins et les éléments de preuve qui ont été fournis à l' UES à titre confidentiel dans le cadre de l'enquête;"                                                                                  
#> [360] "d'autres identifiants susceptibles de révéler des renseignements personnels sur les personnes concernées par l'enquête."                                                                                               
#> [361] "Loi de 2004 sur la protection des renseignements personnels sur la santé\nEn vertu de cette loi, le présent document ne contient aucun renseignement personnel sur la santé de personnes identifiables."               
#> [362] "Autres instances, processus et enquêtes\nIl se peut que certains renseignements aient été omis du présent rapport parce que leur divulgation pourrait compromettre l'intégrité d'autres instances liées a"             
#> [363] ""                                                                                                                                                                                                                      
#> [364] ""                                                                                                                                                                                                                      
#> [365] ""                                                                                                                                                                                                                      
#> [366] ""                                                                                                                                                                                                                      
#> [367] ""                                                                                                                                                                                                                      
#> [368] "Exercice du mandat"                                                                                                                                                                                                    
#> [369] ""                                                                                                                                                                                                                      
#> [370] "En vertu de l'article 15 de la Loi sur l' UES , l'UES peut enquêter sur la conduite d'agents (agents de police, agents spéciaux de la Commission des parcs du Niagara ou agents de la paix en vertu de L"              
#> [371] ""                                                                                                                                                                                                                      
#> [372] ""                                                                                                                                                                                                                      
#> [373] "Le rapport porte sur l'enquête menée par l'UES sur une prétendue agression sexuelle sur un homme de 22 ans (plaignant) par un agent."                                                                                  
#> [374] ""                                                                                                                                                                                                                      
#> [375] ""                                                                                                                                                                                                                      
#> [376] ""                                                                                                                                                                                                                      
#> [377] "L’enquête"                                                                                                                                                                                                             
#> [378] ""                                                                                                                                                                                                                      
#> [379] ""                                                                                                                                                                                                                      
#> [380] "Notification de l' UES\nLe 4 janvier 2021, à 13 h 10, le Service de police de Barrie a communiqué avec l' UES a communiqué avec l' UES pour lui signaler la plainte pour agression sexuelle faite par le "             
#> [381] "L'équipe\nDate et heure de l'envoi de l'équipe : 6 janvier 2021, à 8 h 23\n\nDate et heure d'arrivée de l' UES sur les lieux : 6 janvier 2021 à 11 h 35\n\nNombre d'enquêteurs de l' UES assignés : 3\nNombre "        
#> [382] "Personne concernée (« plaignant »)"                                                                                                                                                                                    
#> [383] "Homme de 22 ans; a participé à une entrevue le 18 février 2021\n\n[Remarque : Une personne concernée (plaignant ou plaignante) est une personne qui, durant une interaction quelconque avec un ou plusieur"            
#> [384] "Témoin civil\nTC A participé à une entrevue le 12 février 2021"                                                                                                                                                        
#> [385] "Agent impliqué\nAI A participé à une entrevue le 28 janvier 2021 et ses notes ont été reçues et examinées"                                                                                                             
#> [386] "Agents témoins\n\nAT no 1 A participé à une entrevue le 15 janvier 2021 et ses notes ont été reçues et examinées\nAT no 2 A participé à une entrevue le 18 janvier 2021 et ses notes ont été reçues et exam"           
#> [387] ""                                                                                                                                                                                                                      
#> [388] ""                                                                                                                                                                                                                      
#> [389] ""                                                                                                                                                                                                                      
#> [390] ""                                                                                                                                                                                                                      
#> [391] ""                                                                                                                                                                                                                      
#> [392] "Éléments de preuve"                                                                                                                                                                                                    
#> [393] ""                                                                                                                                                                                                                      
#> [394] ""                                                                                                                                                                                                                      
#> [395] "Les lieux\nLes lieux n'ont pas été préservés. Il s'agissait de l'intérieur d'une voiture de police hors de la résidence du plaignant, à Barrie."                                                                       
#> [396] "Éléments de preuve sous forme de vidéos, d'enregistrements audio ou de photographies"                                                                                                                                  
#> [397] "Sommaire des enregistrements de communications de la police du 12 septembre 2020\nLes enregistrements ont été reçus du Service de police de Barrie le 20 janvier 2021.\n\nLe 12 septembre 2020, à 5 h 5, le"           
#> [398] "Sommaire de la vidéo de l'enregistrement du 12 septembre 2020\nLes enregistrements vidéo ont été reçus du Service de police de Barrie le 1er février 2021.\n\nLe 12 septembre 2020, à 6 h 12, le plaignant "           
#> [399] "Documents obtenus du service de police\nL' UES a examiné les éléments et documents suivants que lui a remis le Service de police de Barrie entre le 14 janvier 2021 et le 1er février 2021 :"                          
#> [400] ""                                                                                                                                                                                                                      
#> [401] "le rapport d'arrestation;"                                                                                                                                                                                             
#> [402] "l'enregistrement vidéo de la salle d'enregistrement;"                                                                                                                                                                  
#> [403] "les enregistrements de communications;"                                                                                                                                                                                
#> [404] "le rapport du système de répartition assisté par ordinateur;"                                                                                                                                                          
#> [405] "les documents du système de gestion des documents;"                                                                                                                                                                    
#> [406] "la liste des faits;"                                                                                                                                                                                                   
#> [407] "la procédure relative aux arrestations par la police;"                                                                                                                                                                 
#> [408] "la procédure relative à violence familiale;"                                                                                                                                                                           
#> [409] "la procédure relative à l'usage de la force par la police;"                                                                                                                                                            
#> [410] "le registre de formation de l' AI ;"                                                                                                                                                                                   
#> [411] "la liste des agents concernés;"                                                                                                                                                                                        
#> [412] "les notes de l' AI ;"                                                                                                                                                                                                  
#> [413] "les notes de l' AT no 2."                                                                                                                                                                                              
#> [414] "les notes de l' AT no 1;"                                                                                                                                                                                              
#> [415] "la plainte déposée auprès du Bureau du directeur indépendant de l'examen de la police par le plaignant."                                                                                                               
#> [416] ""                                                                                                                                                                                                                      
#> [417] ""                                                                                                                                                                                                                      
#> [418] ""                                                                                                                                                                                                                      
#> [419] ""                                                                                                                                                                                                                      
#> [420] ""                                                                                                                                                                                                                      
#> [421] "Description de l’incident"                                                                                                                                                                                             
#> [422] ""                                                                                                                                                                                                                      
#> [423] "Le scénario qui suit ressort d'après le poids des éléments de preuve recueillis par l' UES . Dans la matinée du 12 septembre 2020, l' AI et l' AT no 1 ont été envoyés à la résidence du plaignant à Bar"              
#> [424] ""                                                                                                                                                                                                                      
#> [425] ""                                                                                                                                                                                                                      
#> [426] ""                                                                                                                                                                                                                      
#> [427] ""                                                                                                                                                                                                                      
#> [428] ""                                                                                                                                                                                                                      
#> [429] "Dispositions législatives pertinentes"                                                                                                                                                                                 
#> [430] ""                                                                                                                                                                                                                      
#> [431] ""                                                                                                                                                                                                                      
#> [432] "Paragraphe 265(2) du Code criminel -- Voies de fait"                                                                                                                                                                   
#> [433] ""                                                                                                                                                                                                                      
#> [434] "265 (1) Commet des voies de fait, ou se livre à une attaque ou une agression, quiconque, selon le cas :"                                                                                                               
#> [435] ""                                                                                                                                                                                                                      
#> [436] "a) d'une manière intentionnelle, emploie la force, directement ou indirectement, contre une autre personne sans son consentement;"                                                                                     
#> [437] ""                                                                                                                                                                                                                      
#> [438] "b) tente ou menace, par un acte ou un geste, d'employer la force contre une autre personne, s'il est en mesure actuelle, ou s'il porte cette personne à croire, pour des motifs raisonnables, qu'il est "              
#> [439] ""                                                                                                                                                                                                                      
#> [440] "c) en portant ostensiblement une arme ou une imitation, aborde ou importune une autre personne ou mendie."                                                                                                             
#> [441] ""                                                                                                                                                                                                                      
#> [442] "(2) Le présent article s'applique à toutes les espèces de voies de fait, y compris les agressions sexuelles, les agressions sexuelles armées, menaces à une tierce personne ou infliction de lésions cor"              
#> [443] ""                                                                                                                                                                                                                      
#> [444] "(3) Pour l'application du présent article, ne constitue pas un consentement le fait pour le plaignant de se soumettre ou de ne pas résister en raison :"                                                               
#> [445] ""                                                                                                                                                                                                                      
#> [446] "a) soit de l'emploi de la force envers le plaignant ou une autre personne;"                                                                                                                                            
#> [447] ""                                                                                                                                                                                                                      
#> [448] "b) soit des menaces d'emploi de la force ou de la crainte de cet emploi envers le plaignant ou une autre personne;"                                                                                                    
#> [449] ""                                                                                                                                                                                                                      
#> [450] "c) soit de la fraude;"                                                                                                                                                                                                 
#> [451] ""                                                                                                                                                                                                                      
#> [452] "d) soit de l'exercice de l'autorité."                                                                                                                                                                                  
#> [453] ""                                                                                                                                                                                                                      
#> [454] "Article 271 du Code criminel -- Agression sexuelle\n271 Quiconque commet une agression sexuelle est coupable :\n\na) soit d'un acte criminel passible d'un emprisonnement maximal de dix ans ou, si le plai"           
#> [455] ""                                                                                                                                                                                                                      
#> [456] ""                                                                                                                                                                                                                      
#> [457] ""                                                                                                                                                                                                                      
#> [458] ""                                                                                                                                                                                                                      
#> [459] ""                                                                                                                                                                                                                      
#> [460] "Analyse et décision du directeur"                                                                                                                                                                                      
#> [461] ""                                                                                                                                                                                                                      
#> [462] "Le 4 janvier 2021, le Service de police de Barrie a avisé l' UES que le plaignant avait déposé auprès du Bureau du directeur indépendant de l'examen de la police une plainte dans laquelle il alléguait"              
#> [463] ""                                                                                                                                                                                                                      
#> [464] ""                                                                                                                                                                                                                      
#> [465] ""                                                                                                                                                                                                                      
#> [466] ""                                                                                                                                                                                                                      
#> [467] ""                                                                                                                                                                                                                      
#> [468] ""                                                                                                                                                                                                                      
#> [469] ""                                                                                                                                                                                                                      
#> [470] ""                                                                                                                                                                                                                      
#> [471] ""                                                                                                                                                                                                                      
#> [472] ""                                                                                                                                                                                                                      
#> [473] "Note:"                                                                                                                                                                                                                 
#> [474] "The signed English original report is authoritative, and any discrepancy between that report and the French and English online versions should be resolved in favour of the original English report."                  
#> [475] ""                                                                                                                                                                                                                      
#> [476] ""                                                                                                                                                                                                                      
#> [477] ""                                                                                                                                                                                                                      
#> [478] ""                                                                                                                                                                                                                      
#> [479] ""                                                                                                                                                                                                                      
#> [480] ""                                                                                                                                                                                                                      
#> [481] ""                                                                                                                                                                                                                      
#> [482] ""                                                                                                                                                                                                                      
#> [483] ""                                                                                                                                                                                                                      
#> [484] ""                                                                                                                                                                                                                      
#> [485] ""                                                                                                                                                                                                                      
#> [486] ""                                                                                                                                                                                                                      
#> [487] ""                                                                                                                                                                                                                      
#> [488] ""                                                                                                                                                                                                                      
#> [489] ""                                                                                                                                                                                                                      
#> [490] ""                                                                                                                                                                                                                      
#> [491] ""                                                                                                                                                                                                                      
#> [492] ""                                                                                                                                                                                                                      
#> [493] ""                                                                                                                                                                                                                      
#> [494] ""                                                                                                                                                                                                                      
#> [495] ""                                                                                                                                                                                                                      
#> [496] ""                                                                                                                                                                                                                      
#> [497] ""                                                                                                                                                                                                                      
#> [498] ""                                                                                                                                                                                                                      
#> [499] ""                                                                                                                                                                                                                      
#> [500] ""                                                                                                                                                                                                                      
#> [501] "The Unit"                                                                                                                                                                                                              
#> [502] ""                                                                                                                                                                                                                      
#> [503] "The Unit\n\nWhat We Can Investigate\n\nInvestigative Process\n\nOur Staff\n\nSIU General and Operational Policies\n\nLegislation\n\nShaping Civilian Oversight"                                                        
#> [504] ""                                                                                                                                                                                                                      
#> [505] ""                                                                                                                                                                                                                      
#> [506] "Programs and Services"                                                                                                                                                                                                 
#> [507] ""                                                                                                                                                                                                                      
#> [508] "Programs and Services\n\nAffected Persons Program\n\nOutreach Program\n\nDirector's Resource Committee\n\nFirst Nations, Inuit and Métis Liaison Program\n\nRace-Based Data Collection\n\nAccessibility"               
#> [509] ""                                                                                                                                                                                                                      
#> [510] ""                                                                                                                                                                                                                      
#> [511] "Public Reports"                                                                                                                                                                                                        
#> [512] ""                                                                                                                                                                                                                      
#> [513] "Public Reports\n\nDirector's Reports\n\nSIU Annual Report 2025-2026\n\nAnalysis of Special Investigations Unit Race-Based Data\n\nThe SIU and Race-based Data Collection, Backgrounder\n\nSIU Director’s Expense R"    
#> [514] ""                                                                                                                                                                                                                      
#> [515] ""                                                                                                                                                                                                                      
#> [516] "Contact Us"                                                                                                                                                                                                            
#> [517] ""                                                                                                                                                                                                                      
#> [518] "I Have Been Seriously Injured\n\nI've Witnessed an Incident\n\nSIU Outreach Request\n\nContact Us\n\nVideo/Photo Uploads\n\nUseful Links\n\nCareers"                                                                   
#> [519] ""                                                                                                                                                                                                                      
#> [520] ""                                                                                                                                                                                                                      
#> [521] ""                                                                                                                                                                                                                      
#> [522] "Media Centre"                                                                                                                                                                                                          
#> [523] ""                                                                                                                                                                                                                      
#> [524] "Media Centre\n\nNews Releases\n\nStatus of SIU Cases\n\nBreakdown of Occurrences\n\nSIU on X\n\nEmail Alerts - News Releases\n\nMedia Contact\n\nAccess to Information\n\nFAQs\n\nCase Numbers"                        
#> [525] ""                                                                                                                                                                                                                      
#> [526] ""                                                                                                                                                                                                                      
#> [527] ""                                                                                                                                                                                                                      
#> [528] ""                                                                                                                                                                                                                      
#> [529] ""                                                                                                                                                                                                                      
#> [530] ""                                                                                                                                                                                                                      
#> [531] "CONTACT US"                                                                                                                                                                                                            
#> [532] "1.800.787.8529"                                                                                                                                                                                                        
#> [533] ""                                                                                                                                                                                                                      
#> [534] "Special Investigations Unit\n5090 Commerce Boulevard\nMississauga, ON\nL4W 5M4"                                                                                                                                        
#> [535] ""                                                                                                                                                                                                                      
#> [536] ""                                                                                                                                                                                                                      
#> [537] ""                                                                                                                                                                                                                      
#> [538] ""                                                                                                                                                                                                                      
#> [539] ""                                                                                                                                                                                                                      
#> [540] ""                                                                                                                                                                                                                      
#> [541] ""                                                                                                                                                                                                                      
#> [542] ""                                                                                                                                                                                                                      
#> [543] ""                                                                                                                                                                                                                      
#> [544] ""                                                                                                                                                                                                                      
#> [545] ""                                                                                                                                                                                                                      
#> [546] ""                                                                                                                                                                                                                      
#> [547] ""                                                                                                                                                                                                                      
#> [548] ""                                                                                                                                                                                                                      
#> [549] ""                                                                                                                                                                                                                      
#> [550] ""                                                                                                                                                                                                                      
#> [551] ""                                                                                                                                                                                                                      
#> [552] ""                                                                                                                                                                                                                      
#> [553] "© Copyright 2026. All Rights Reserved."                                                                                                                                                                                
#> [554] ""                                                                                                                                                                                                                      
#> [555] ""                                                                                                                                                                                                                      
#> [556] ""                                                                                                                                                                                                                      
#> [557] ""                                                                                                                                                                                                                      
#> [558] "Sitemap"                                                                                                                                                                                                               
#> [559] "Accessibility"                                                                                                                                                                                                         
#> [560] "Privacy"                                                                                                                                                                                                               
#> [561] "Important Notices"                                                                                                                                                                                                     
#> [562] "King's Printer for Ontario"                                                                                                                                                                                            
#> [563] ""                                                                                                                                                                                                                      
#> [564] ""                                                                                                                                                                                                                      
#> [565] ""                                                                                                                                                                                                                      
#> [566] ""                                                                                                                                                                                                                      
#> [567] ""                                                                                                                                                                                                                      
#> [568] ""                                                                                                                                                                                                                      
#> [569] ""                                                                                                                                                                                                                      
#> [570] ""                                                                                                                                                                                                                      
#> [571] ""                                                                                                                                                                                                                      
#> [572] ""                                                                                                                                                                                                                      
#> [573] ""                                                                                                                                                                                                                      
#> [574] ""                                                                                                                                                                                                                      
#> [575] ""                                                                                                                                                                                                                      
#> [576] ""                                                                                                                                                                                                                      
#> [577] ""                                                                                                                                                                                                                      
#> [578] ""                                                                                                                                                                                                                      
#> [579] ""                                                                                                                                                                                                                      
#> [580] ""                                                                                                                                                                                                                      
#> [581] ""                                                                                                                                                                                                                      
#> [582] ""                                                                                                                                                                                                                      
#> [583] ""                                                                                                                                                                                                                      
#> [584] ""                                                                                                                                                                                                                      
#> [585] ""                                                                                                                                                                                                                      
#> [586] ""                                                                                                                                                                                                                      
#> [587] ""                                                                                                                                                                                                                      
#> [588] ""                                                                                                                                                                                                                      
#> [589] ""                                                                                                                                                                                                                      
#> [590] ""                                                                                                                                                                                                                      
#> [591] ""                                                                                                                                                                                                                      
#> [592] ""                                                                                                                                                                                                                      
#> [593] ""                                                                                                                                                                                                                      
#> [594] ""                                                                                                                                                                                                                      
#> [595] ""                                                                                                                                                                                                                      
#> [596] ""                                                                                                                                                                                                                      
#> [597] ""                                                                                                                                                                                                                      
#> [598] ""                                                                                                                                                                                                                      
#> [599] ""                                                                                                                                                                                                                      
#> [600] ""                                                                                                                                                                                                                      
#> [601] ""                                                                                                                                                                                                                      
#> [602] ""                                                                                                                                                                                                                      
#> [603] ""                                                                                                                                                                                                                      
#> [604] ""                                                                                                                                                                                                                      
#> [605] ""                                                                                                                                                                                                                      
#> [606] ""                                                                                                                                                                                                                      
#> [607] ""                                                                                                                                                                                                                      
#> [608] ""                                                                                                                                                                                                                      
#> [609] ""                                                                                                                                                                                                                      
#> [610] ""                                                                                                                                                                                                                      
#> [611] "(function(i,s,o,g,r,a,m){i['GoogleAnalyticsObject']=r;i[r]=i[r]||function(){"                                                                                                                                          
#> [612] "(i[r].q=i[r].q||[]).push(arguments)},i[r].l=1*new Date();a=s.createElement(o),"                                                                                                                                        
#> [613] "m=s.getElementsByTagName(o)[0];a.async=1;a.src=g;m.parentNode.insertBefore(a,m)"                                                                                                                                       
#> [614] "})(window,document,'script','https://www.google-analytics.com/analytics.js','ga');"                                                                                                                                    
#> [615] ""                                                                                                                                                                                                                      
#> [616] "ga('create', 'UA-3211351-6', 'auto');"                                                                                                                                                                                 
#> [617] "ga('send', 'pageview');"                                                                                                                                                                                               
#> [618] ""                                                                                                                                                                                                                      
#> [619] ""                                                                                                                                                                                                                      
#> [620] ""                                                                                                                                                                                                                      
#> [621] ""                                                                                                                                                                                                                      
#> [622] "/* make underline wider */"                                                                                                                                                                                            
#> [623] "var b = document.getElementsByClassName(\"page-header-title-border visible\");"                                                                                                                                        
#> [624] "var nw = b[0].style.width;"                                                                                                                                                                                            
#> [625] "// remove 'px'"                                                                                                                                                                                                        
#> [626] "nw = nw.replace(\"px\", \"\");"                                                                                                                                                                                        
#> [627] "nw = nw * 1.33;"                                                                                                                                                                                                       
#> [628] "b[0].style.width = nw+\"px\";"                                                                                                                                                                                         
#> [629] ""                                                                                                                                                                                                                      
#> [630] ""                                                                                                                                                                                                                      
#> [631] ""                                                                                                                                                                                                                      
#> [632] "/* scroll back to footnote in text */"                                                                                                                                                                                 
#> [633] "function fnScroll(fn){"                                                                                                                                                                                                
#> [634] ""                                                                                                                                                                                                                      
#> [635] "var offset = 125;"                                                                                                                                                                                                     
#> [636] "window.scrollTo({"                                                                                                                                                                                                     
#> [637] "behavior: 'smooth',"                                                                                                                                                                                                   
#> [638] "top:"                                                                                                                                                                                                                  
#> [639] "document.querySelector(fn).getBoundingClientRect().top -"                                                                                                                                                              
#> [640] "document.body.getBoundingClientRect().top -"                                                                                                                                                                           
#> [641] "offset,"                                                                                                                                                                                                               
#> [642] "})"                                                                                                                                                                                                                    
#> [643] ""                                                                                                                                                                                                                      
#> [644] "}"                                                                                                                                                                                                                     
#> [645] ""                                                                                                                                                                                                                      
#> [646] ""                                                                                                                                                                                                                      
#> [647] ""                                                                                                                                                                                                                      
#> [648] ""                                                                                                                                                                                                                      
#> [649] ""
try(ovrget(0, tempfile()))
#> Error : ovrget: `drid` must be one positive report number (the drid of the report's address).
```

### Counts from the FBI’s Crime Data Explorer

[`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md):
Asks the interface (API) of the FBI’s Crime Data Explorer for counts and
rates of crime by month, of the nation, a state or an agency, and
returns them as a tidy table. The counts are those the FBI publishes; as
works of the United States government they are not subject to copyright
in the United States (17 U.S.C. 105), and the Explorer’s own terms apply
to the use of the interface. `what` is one of the interface’s groups:
`"summarized"` (offenses and clearances of the Summary Reporting
System), `"arrest"`, `"hate"` (hate crime by bias), `"nibrs"` (offenses
of the National Incident-Based Reporting System), `"shr"` (expanded
homicide data), `"property"` (expanded property data, the supplement to
Return A), `"pe"` (police employees, by year) and `"agency"` (the
agencies of a state, with their ORI codes).

``` r

## Not run:
##D # needs the internet and a key in FBI_API_KEY
##D v <- fbiget("summarized", "VT", "V", from = 2022)
##D head(v)
##D attr(v, "source")
##D a <- fbiget("agency", "VT")
##D fbiget("pe", "VT", from = 2020, to = 2022)
## End(Not run)
try(fbiget("nibrs", "VT", from = 2022))
#> Error : fbiget: `offense` is needed for what = "nibrs".
```

### The FBI’s bulk files of crime data

[`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md):
Lists, and with `dir` downloads, the files of the FBI’s Crime Data
Explorer (its “Documents & Downloads”; works of the United States
government, not subject to copyright in the United States, 17 U.S.C.
105; the copies listed by `"alt"` carry the terms of their own
publishers): the NIBRS incident files of a state and year (`"nibrs"`),
the master files of the Summary Reporting System (`"srs"`: Return A,
arrests, arson, cargo theft, hate crime, human trafficking, law
enforcement employees, NIBRS flat files, the Supplementary Homicide
Reports and the Supplement to Return A), the hate crime files (`"hate"`)
and the files of Law Enforcement Officers Killed and Assaulted
(`"leoka"`). `"alt"` lists, without asking the internet, the
research-ready copies kept elsewhere: the series of the National Archive
of Criminal Justice Data at ICPSR and Jacob Kaplan’s concatenated files
at openICPSR. Those need the user’s own sign-in, and the package
downloads none of them.

``` r

fbiblk("alt")[, c("publisher", "doi")]
#>           publisher             doi
#> 1      NACJD, ICPSR            <NA>
#> 2      NACJD, ICPSR            <NA>
#> 3 Kaplan, openICPSR 10.3886/E100707
#> 4 Kaplan, openICPSR 10.3886/E118281
#> 5 Kaplan, openICPSR 10.3886/E102263
#> 6 Kaplan, openICPSR 10.3886/E103500
#> 7 Kaplan, openICPSR 10.3886/E100699
#> 8 Kaplan, openICPSR 10.3886/E102180
# needs the internet
f <- fbiblk("nibrs", state = "VT", year = 2022)
g <- fbiblk("nibrs", state = "VT", year = 2022, dir = tempdir())
g$sha256
#> [1] "7e5b168919390294e3a7f25459ca917552c70e79fce01ba4fa06567a7af92146"
fbiblk("srs", year = 2023)[, c("file", "key")]
#>                 file                                                       key
#> 1              arson                         master_files/arson/arson-2023.zip
#> 2                asr                             master_files/asr/asr-2023.zip
#> 3        cargo-theft             master_files/cargo-theft/cargo-theft-2023.zip
#> 4         hate-crime               master_files/hate-crime/hate-crime-2023.zip
#> 5  human-trafficking master_files/human-trafficking/human-trafficking-2023.zip
#> 6                 pe                               master_files/pe/pe-2023.zip
#> 7              nibrs                         master_files/nibrs/nibrs-2023.zip
#> 8               reta                           master_files/reta/reta-2023.zip
#> 9                shr                             master_files/shr/shr-2023.zip
#> 10              supp                           master_files/supp/supp-2023.zip
try(fbiblk("srs", state = "VT"))
#> Error : fbiblk: `state` is for the set "nibrs" only.
```

### Join the segments of NIBRS into one table

[`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md):
The National Incident-Based Reporting System (NIBRS) records each
incident in segments: the incident, its offenses, victims, offenders,
arrestees and property, each a table of the FBI’s bulk files for a state
and year
([`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)).
[`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md)
joins them into one table at the unit of the analysis, with the names of
the offenses, and counts the rows that did not find their partner.
Counts at one unit do not carry to another: an incident with two
offenses and three victims is one incident, two offenses and, by the
victim-offense table, as many victim-offense pairs as the agency linked;
the FBI’s README in each download warns not to assume that every offense
of an incident has every victim.

``` r

tabs <- list(
  NIBRS_incident = data.frame(incident_id = c(1, 2), agency_id = 7,
                              incident_hour = c(12, 3)),
  NIBRS_OFFENSE = data.frame(offense_id = c(11, 12, 21),
                             incident_id = c(1, 1, 2),
                             offense_code = c("13A", "290", "23H")),
  NIBRS_OFFENSE_TYPE = data.frame(
    offense_code = c("13A", "23H", "290"),
    offense_name = c("Aggravated Assault", "All Other Larceny",
                     "Destruction/Damage/Vandalism of Property"),
    crime_against = c("Person", "Property", "Property"),
    offense_category_name = c("Assault Offenses",
                              "Larceny/Theft Offenses",
                              "Destruction/Damage/Vandalism of Property")
  ),
  NIBRS_VICTIM = data.frame(victim_id = c(101, 201),
                            incident_id = c(1, 2), age_num = c(34, 61)),
  NIBRS_VICTIM_OFFENSE = data.frame(victim_id = c(101, 101, 201),
                                    offense_id = c(11, 12, 21))
)
nibjn(tabs)
#>   offense_id incident_id offense_code                             offense_name
#> 1         11           1          13A                       Aggravated Assault
#> 2         12           1          290 Destruction/Damage/Vandalism of Property
#> 3         21           2          23H                        All Other Larceny
#>   crime_against                    offense_category_name nvic agency_id incident_hour
#> 1        Person                         Assault Offenses    1         7            12
#> 2      Property Destruction/Damage/Vandalism of Property    1         7            12
#> 3      Property                   Larceny/Theft Offenses    1         7             3
nibjn(tabs, "victim")
#>   victim_id offense_id incident_id age_num offense_code
#> 1       101         11           1      34          13A
#> 2       101         12           1      34          290
#> 3       201         21           2      61          23H
#>                               offense_name crime_against
#> 1                       Aggravated Assault        Person
#> 2 Destruction/Damage/Vandalism of Property      Property
#> 3                        All Other Larceny      Property
#>                      offense_category_name agency_id incident_hour
#> 1                         Assault Offenses         7            12
#> 2 Destruction/Damage/Vandalism of Property         7            12
#> 3                   Larceny/Theft Offenses         7             3
nibjn(tabs, "incident")
#>   incident_id agency_id incident_hour noff nvic
#> 1           1         7            12    2    1
#> 2           2         7             3    1    1
try(nibjn(tabs[-1]))
#> Error : nibjn: `tabs` has no table `incident`, which unit "offense" needs.
```

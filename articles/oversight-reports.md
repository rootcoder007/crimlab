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
#>   [7] "(function(){"                                                                                                                                                                                             
#>   [8] "setTimeout(function(){"                                                                                                                                                                                   
#>   [9] "window.location.reload();"                                                                                                                                                                                
#>  [10] "}, 5000);"                                                                                                                                                                                                
#>  [11] "}())"                                                                                                                                                                                                     
#>  [12] ""                                                                                                                                                                                                         
#>  [13] ""                                                                                                                                                                                                         
#>  [14] "One moment, please..."                                                                                                                                                                                    
#>  [15] ""                                                                                                                                                                                                         
#>  [16] ".spinner {"                                                                                                                                                                                               
#>  [17] "-webkit-animation: spin 1s ease-out;"                                                                                                                                                                     
#>  [18] "animation: spin 1s ease-out;"                                                                                                                                                                             
#>  [19] "}"                                                                                                                                                                                                        
#>  [20] "@keyframes spin {"                                                                                                                                                                                        
#>  [21] "0% {"                                                                                                                                                                                                     
#>  [22] "-webkit-transform: rotate(0deg);"                                                                                                                                                                         
#>  [23] "-moz-transform: rotate(0deg);"                                                                                                                                                                            
#>  [24] "-ms-transform: rotate(0deg);"                                                                                                                                                                             
#>  [25] "-o-transform: rotate(0deg);"                                                                                                                                                                              
#>  [26] "transform: rotate(0deg);"                                                                                                                                                                                 
#>  [27] "}"                                                                                                                                                                                                        
#>  [28] "100% {"                                                                                                                                                                                                   
#>  [29] "-webkit-transform: rotate(360deg);"                                                                                                                                                                       
#>  [30] "-moz-transform: rotate(360deg);"                                                                                                                                                                          
#>  [31] "-ms-transform: rotate(360deg);"                                                                                                                                                                           
#>  [32] "-o-transform: rotate(360deg);"                                                                                                                                                                            
#>  [33] "transform: rotate(360deg);"                                                                                                                                                                               
#>  [34] "}"                                                                                                                                                                                                        
#>  [35] "}"                                                                                                                                                                                                        
#>  [36] "#outer-container {"                                                                                                                                                                                       
#>  [37] "text-align: center;"                                                                                                                                                                                      
#>  [38] "}"                                                                                                                                                                                                        
#>  [39] "#container {"                                                                                                                                                                                             
#>  [40] "display: inline-block;"                                                                                                                                                                                   
#>  [41] "height: 100px;"                                                                                                                                                                                           
#>  [42] "}"                                                                                                                                                                                                        
#>  [43] "#text {"                                                                                                                                                                                                  
#>  [44] "float: left;"                                                                                                                                                                                             
#>  [45] "height: 100px;"                                                                                                                                                                                           
#>  [46] "line-height: 100px;"                                                                                                                                                                                      
#>  [47] "font-size: 3rem;"                                                                                                                                                                                         
#>  [48] "font-family: \"Montserrat\", sans-serif;"                                                                                                                                                                 
#>  [49] "font-optical-sizing: auto;"                                                                                                                                                                               
#>  [50] "font-weight: 400;"                                                                                                                                                                                        
#>  [51] "font-style: normal;"                                                                                                                                                                                      
#>  [52] "padding: 0 .4em 0 .2em;"                                                                                                                                                                                  
#>  [53] "letter-spacing: 0.06em;"                                                                                                                                                                                  
#>  [54] "color: rgba(38, 122, 72, 0.86);"                                                                                                                                                                          
#>  [55] "}"                                                                                                                                                                                                        
#>  [56] "@media (min-height: 180px) {"                                                                                                                                                                             
#>  [57] "#outer-container {"                                                                                                                                                                                       
#>  [58] "margin-top: 0;"                                                                                                                                                                                           
#>  [59] "}"                                                                                                                                                                                                        
#>  [60] "}"                                                                                                                                                                                                        
#>  [61] "@media (min-height: 360px) {"                                                                                                                                                                             
#>  [62] "#outer-container {"                                                                                                                                                                                       
#>  [63] "margin-top: 5%;"                                                                                                                                                                                          
#>  [64] "}"                                                                                                                                                                                                        
#>  [65] "}"                                                                                                                                                                                                        
#>  [66] "@media (min-height: 540px) {"                                                                                                                                                                             
#>  [67] "#outer-container {"                                                                                                                                                                                       
#>  [68] "margin-top: 10%;"                                                                                                                                                                                         
#>  [69] "}"                                                                                                                                                                                                        
#>  [70] "}"                                                                                                                                                                                                        
#>  [71] "@media (min-height: 720px) {"                                                                                                                                                                             
#>  [72] "#outer-container {"                                                                                                                                                                                       
#>  [73] "margin-top: 20%;"                                                                                                                                                                                         
#>  [74] "}"                                                                                                                                                                                                        
#>  [75] "}"                                                                                                                                                                                                        
#>  [76] "@media (min-width: 1450px) {"                                                                                                                                                                             
#>  [77] ".throbber {"                                                                                                                                                                                              
#>  [78] "width: 90px;"                                                                                                                                                                                             
#>  [79] "height: 90px;"                                                                                                                                                                                            
#>  [80] "float: left;"                                                                                                                                                                                             
#>  [81] "padding: 5px 0 5px 5px;"                                                                                                                                                                                  
#>  [82] "opacity: 0.86;"                                                                                                                                                                                           
#>  [83] "}"                                                                                                                                                                                                        
#>  [84] "#container {"                                                                                                                                                                                             
#>  [85] "display: inline-block;"                                                                                                                                                                                   
#>  [86] "border: 3px solid rgb(38, 122, 72, 0.86);"                                                                                                                                                                
#>  [87] "border-radius: 51px;"                                                                                                                                                                                     
#>  [88] "height: 100px;"                                                                                                                                                                                           
#>  [89] "}"                                                                                                                                                                                                        
#>  [90] "}"                                                                                                                                                                                                        
#>  [91] ""                                                                                                                                                                                                         
#>  [92] ""                                                                                                                                                                                                         
#>  [93] ""                                                                                                                                                                                                         
#>  [94] ""                                                                                                                                                                                                         
#>  [95] ""                                                                                                                                                                                                         
#>  [96] ""                                                                                                                                                                                                         
#>  [97] ""                                                                                                                                                                                                         
#>  [98] "<svg class=\"spinner\" width=\"90px\" height=\"90px\" viewBox=\"0 0 47 47\""                                                                                                                              
#>  [99] "version=\"1.1\""                                                                                                                                                                                          
#> [100] "xmlns=\"http://www.w3.org/2000/svg\""                                                                                                                                                                     
#> [101] "xmlns:xlink=\"http://www.w3.org/1999/xlink\">"                                                                                                                                                            
#> [102] "Loader"                                                                                                                                                                                                   
#> [103] ""                                                                                                                                                                                                         
#> [104] "<polygon id=\"path-1\""                                                                                                                                                                                   
#> [105] "points=\"0 0.375484146 0 15.7255695 15.7013244 15.7255695 15.7013244 0.375484146 0 0.375484146\">"                                                                                                        
#> [106] ""                                                                                                                                                                                                         
#> [107] "<g id=\"Page-1\" stroke=\"none\" stroke-width=\"1\" fill=\"none\""                                                                                                                                        
#> [108] "fill-rule=\"evenodd\">"                                                                                                                                                                                   
#> [109] ""                                                                                                                                                                                                         
#> [110] ""                                                                                                                                                                                                         
#> [111] "<path d=\"M22.6150244,4.52988293 C23.1538049,3.06256585 23.6031707,1.59582195 24.231939,0.158882927 C25.1902805,2.22459024 25.8190488,4.43989512 26.7768171,6.47579756 C29.1417195,7.40376098 31.7164024,"
#> [112] "id=\"Fill-1\" fill=\"#467C45\">"                                                                                                                                                                          
#> [113] "<path d=\"M13.7718598,8.94461585 C16.1424939,7.68077439 18.4500793,6.28968902 20.8207134,5.02527439 C18.9240915,10.8412378 16.7747012,16.5614817 14.8465549,22.3774451 C12.7292622,18.3950549 10.895689,1"
#> [114] "id=\"Fill-3\" fill=\"#467C45\">"                                                                                                                                                                          
#> [115] "<path d=\"M24.2134256,15.0745049 C29.4602305,12.4969561 34.7379866,9.91940732 40.0157427,7.4031878 C39.1565598,9.61276098 38.1747183,11.7300537 37.2232549,13.9086756 C38.4504134,16.2099561 39.9544134,1"
#> [116] "id=\"Fill-5\" fill=\"#467C45\">"                                                                                                                                                                          
#> [117] "<g id=\"Group-9\""                                                                                                                                                                                        
#> [118] "transform=\"translate(0.000000, 11.919659)\">"                                                                                                                                                            
#> [119] ""                                                                                                                                                                                                         
#> [120] ""                                                                                                                                                                                                         
#> [121] ""                                                                                                                                                                                                         
#> [122] ""                                                                                                                                                                                                         
#> [123] "<path d=\"M8.34869024,0.375484146 C9.93064146,3.33419146 11.2781659,6.43963049 12.7426171,9.45622805 C13.7387878,11.5362646 14.793422,13.5876427 15.7013244,15.7255695 C10.4579585,13.9091915 5.21401951,"
#> [124] "id=\"Fill-7\" fill=\"#467C45\""                                                                                                                                                                           
#> [125] "mask=\"url(#mask-2)\">"                                                                                                                                                                                   
#> [126] ""                                                                                                                                                                                                         
#> [127] "<path d=\"M29.1793195,18.0496049 C33.5600634,19.4670561 37.9081366,21.0776659 42.2888805,22.5593122 C43.6742341,23.0745927 45.1558805,23.4609098 46.5085634,24.1372512 C44.2216122,25.039422 41.9025634,2"
#> [128] "id=\"Fill-10\" fill=\"#467C45\">"                                                                                                                                                                         
#> [129] "<path d=\"M28.9972232,29.3489207 C29.5789915,27.69475 30.0684793,26.0113476 30.7419549,24.3887012 C31.538089,25.7660305 32.1811866,27.2356402 32.9154183,28.6444939 C34.7220524,32.4709817 36.68115,36.20"
#> [130] "id=\"Fill-12\" fill=\"#467C45\">"                                                                                                                                                                         
#> [131] "<path d=\"M4.97133902,25.64555 C9.93385122,27.1873793 14.7737049,29.036428 19.6748878,30.6705378 C20.4148512,30.9170012 21.1542415,31.1944159 21.8328756,31.5337329 C16.5304732,33.9685622 11.3214976,36."
#> [132] "id=\"Fill-14\" fill=\"#467C45\">"                                                                                                                                                                         
#> [133] "<path d=\"M15.4549183,35.8770488 C19.4671134,33.9317073 23.4483573,31.8952317 27.4915037,30.0433171 C26.4110768,33.6542927 25.0222841,37.203939 23.8186256,40.8143415 C23.1090402,42.7275854 22.5530646,4"
#> [134] "id=\"Fill-16\" fill=\"#467C45\">"                                                                                                                                                                         
#> [135] ""                                                                                                                                                                                                         
#> [136] ""                                                                                                                                                                                                         
#> [137] ""                                                                                                                                                                                                         
#> [138] ""                                                                                                                                                                                                         
#> [139] ""                                                                                                                                                                                                         
#> [140] ""                                                                                                                                                                                                         
#> [141] "Please wait while your request is being verified..."                                                                                                                                                      
#> [142] ""                                                                                                                                                                                                         
#> [143] ""                                                                                                                                                                                                         
#> [144] ""                                                                                                                                                                                                         
#> [145] ""                                                                                                                                                                                                         
#> [146] ""                                                                                                                                                                                                         
#> [147] "var a0u=a0a;(function(O,m){var a0h={O:0x157,m:0x15d,V:0x154,a:0x16e,r:0x16c},x=a0a,V=O();while(!![]){try{var a=parseInt(x(a0h.O))/0x1+-parseInt(x(0x16b))/0x2*(parseInt(x(a0h.m))/0x3)+parseInt(x(a0h.V)" 
#> [148] ""                                                                                                                                                                                                         
#> [149] ""                                                                                                                                                                                                         
#> [150] ""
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

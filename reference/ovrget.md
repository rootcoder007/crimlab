# Fetch one police oversight report

Downloads a director's report of Ontario's Special Investigations Unit
by its report number, as the page the Unit serves, to a file.
[`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md)
then gives its text and
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
codes it into fields.

## Usage

``` r
ovrget(drid, dest, lang = c("en", "fr"), over = FALSE, wait = 120)
```

## Arguments

- drid:

  The report number: one positive whole number.

- dest:

  The file to write.

- lang:

  `"en"` (the default) or `"fr"`.

- over:

  `TRUE` replaces `dest` when it exists; `FALSE` (default) refuses.

- wait:

  The seconds to wait for the page, one positive number (default 120).

## Value

As
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md):
invisibly, a list of `path`, `bytes`, `sha256` and `url`. Without the
internet, or when the publisher does not answer, a message saying why
and an invisible `NULL` (no error).

## Details

The report number is the `drid` in the address of a report's page. The
Unit publishes each report in English and in French. The request is one
GET of `https://www.siu.on.ca/<lang>/directors_report_details.php?drid=`
`<drid>`, through
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md);
the page is saved as served, and nothing checks that it holds a report
(a number with no report gives whatever page the Unit serves for it).
The page is the Unit's: its use is governed by the terms stated on the
Unit's site; the package holds no report. When the site cannot be
reached, the call stops with the error of
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
and leaves no file at `dest`.

Errors: `drid` not one positive whole number; `lang` not `"en"` or
`"fr"`; those of
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md).

## Other languages

The function is in the command line (`crimlab ovrget ...`) and in the
Python, Go, Rust, Java and JavaScript bindings, by the same name and
arguments. There the request it makes and the reading of each answer are
the package's C++ code (cli/jweb.inc; R keeps its own reading and base
R's download functions, and reference cases check that both give the
same result from the same answers). The bytes are moved by each
language's standard library (Python `urllib`, Go `net/http`, Java
`java.net.http`, JavaScript `fetch()`); the command line and the Rust
crate fetch over https through noqtis when built with it, else through
the system's libcurl, loaded when needed, else refuse with "built
without HTTPS support: install noqtis and rebuild, or pass a saved
response" (`crimlab -V` names the transport). Each also runs from saved
answers (`crimlab -r FILE`, the argument `resp`) and from a fetch
function of the caller's. Each sends the User-Agent
`crimlab/<version> (+https://crimlab.dev)` and no other header of its
own, verifies certificates and host names, follows redirects only to the
same host and never from https to http, and keeps nothing but what R
keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2 its transport
cannot reach the hosts that offer nothing newer (Statistics Canada's
www150.statcan.gc.ca and the Socrata portals of New York City, Chicago
and Los Angeles, as of November 2026); libcurl and the standard
libraries can. R's fetching of a large file in chunks that a later call
continues is R's alone: elsewhere a file comes in one request, tried
again as R tries it.

## References

Special Investigations Unit Act, 2019, S.O. 2019, c. 1, Sched. 5
(Ontario).

Special Investigations Unit. *Director's reports*.
<https://www.siu.on.ca/en/directors_reports.php>

## See also

[`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md),
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md);
[`srcls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
for other sources.

## Examples

``` r
# \donttest{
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
# }
try(ovrget(0, tempfile()))
#> Error : ovrget: `drid` must be one positive report number (the drid of the report's address).
```

# SPDX-License-Identifier: AGPL-3.0-or-later
#
# Draw a map specification as one self-contained HTML file.
#
# lfspec() describes a map as data: a centre, a zoom and the points in degrees,
# and says plainly that nothing is drawn or fetched. This draws it. The result
# is a single file with the points in inline SVG and the panning, zooming and
# tooltips in inline script: no tile request, no library, no network at all, so
# it opens on a machine that has never seen the internet and it cannot tell a
# tile server which places the analyst is looking at.
#
# The points are projected in R, because Web Mercator is arithmetic and belongs
# with the rest of the arithmetic. The script only scales and translates, and
# fits the points to the window on load, since a specification's zoom level says
# nothing about how tightly one particular set of points is clustered.

#' A map as one self-contained HTML file
#'
#' Renders the specification from [lfspec()] as inline SVG with inline script.
#' The file opens offline, fits the points to the window, pans by dragging,
#' zooms on the wheel or with the buttons, and shows each point's coordinates
#' on hover.
#'
#' @param spec A specification from [lfspec()].
#' @param file Where to write. `NULL` returns the HTML as a character string
#'   instead, which is what the example uses.
#' @param title The page title.
#' @param radius Radius of each point in pixels.
#' @return The path written, invisibly, or the HTML when `file` is `NULL`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- lfspec(spobj(data.frame(lon = c(-0.13, -0.12),
#'   lat = c(51.50, 51.51))))
#' substr(svgmap(s), 1, 15)
#' @export
svgmap <- function(spec, file = NULL, title = "Crime points",
                   radius = 4) {
  if (!is.list(spec) || is.null(spec$points)) {
    stop("`spec` must come from lfspec()", call. = FALSE)
  }
  pts <- spec$points
  if (!is.matrix(pts) || ncol(pts) != 2L) {
    stop("`spec$points` must be a two-column matrix of lon and lat",
         call. = FALSE)
  }
  if (is.null(spec$center) || is.null(spec$zoom)) {
    stop("`spec` needs a centre and a zoom", call. = FALSE)
  }
  lon <- as.numeric(pts[, 1L])
  lat <- as.numeric(pts[, 2L])
  keep <- is.finite(lon) & is.finite(lat)
  html <- svgmap_html(lon[keep], lat[keep], title, radius)
  if (is.null(file)) {
    return(html)
  }
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}

#' Web Mercator, in units of one 256-wide world
#' @noRd
svgmap_merc <- function(lon, lat) {
  r <- lat * pi / 180
  cbind(
    x = 256 * (lon + 180) / 360,
    y = 256 * (0.5 - log(tan(pi / 4 + r / 2)) / (2 * pi))
  )
}

#' @noRd
svgmap_html <- function(lon, lat, title, radius) {
  m <- svgmap_merc(lon, lat)
  circles <- paste0(
    '<circle class="pt" data-x="', fmt(m[, 1L]), '" data-y="', fmt(m[, 2L]),
    '" data-lon="', fmt(lon), '" data-lat="', fmt(lat), '"></circle>'
  )
  circles <- paste(circles, collapse = "")
  paste0(
    "<!DOCTYPE html>\n<html><head><meta charset=\"utf-8\">",
    "<title>", esc(title), "</title>\n<style>",
    "html,body{margin:0;height:100%;font:13px system-ui,sans-serif}",
    "#wrap{position:relative;height:100%;overflow:hidden;",
    "background:#f4f4f2}",
    "svg{display:block;cursor:grab;touch-action:none}",
    "circle.pt{fill:#b3261e;fill-opacity:.55;stroke:#7a1a14;",
    "stroke-width:.5}",
    "#bar{position:absolute;left:8px;top:8px;background:#fff;",
    "border:1px solid #ccc;border-radius:4px;padding:4px 6px}",
    "button{font:inherit;padding:1px 7px;margin:0 1px}",
    "#tip{position:absolute;background:#fff;border:1px solid #999;",
    "padding:2px 5px;display:none;pointer-events:none;",
    "border-radius:3px;white-space:nowrap}",
    "</style></head><body><div id=\"wrap\">",
    "<div id=\"bar\"><button id=\"in\">+</button>",
    "<button id=\"out\">&minus;</button>",
    "<span id=\"n\">", length(lon), " points</span></div>",
    "<svg id=\"m\" width=\"100%\" height=\"100%\"><g id=\"g\">",
    circles, "</g></svg><div id=\"tip\"></div></div>",
    "<script>\n",
    "var g=document.getElementById('g'),svg=document.getElementById('m');\n",
    "var tip=document.getElementById('tip'),R=", fmt(radius), ";\n",
    "var pts=g.querySelectorAll('circle'),s=1,tx=0,ty=0;\n",
    "function draw(){for(var i=0;i<pts.length;i++){var p=pts[i];\n",
    "p.setAttribute('cx',tx+s*(+p.dataset.x));\n",
    "p.setAttribute('cy',ty+s*(+p.dataset.y));\n",
    "p.setAttribute('r',R);}}\n",
    "function fit(){if(!pts.length)return;var w=svg.clientWidth,",
    "h=svg.clientHeight,ax=1e9,bx=-1e9,ay=1e9,by=-1e9;\n",
    "for(var i=0;i<pts.length;i++){var x=+pts[i].dataset.x,",
    "y=+pts[i].dataset.y;\n",
    "if(x<ax)ax=x;if(x>bx)bx=x;if(y<ay)ay=y;if(y>by)by=y;}\n",
    "var dx=Math.max(bx-ax,1e-6),dy=Math.max(by-ay,1e-6);\n",
    "s=0.8*Math.min(w/dx,h/dy);tx=w/2-s*(ax+bx)/2;ty=h/2-s*(ay+by)/2;\n",
    "draw();}\n",
    "svg.addEventListener('wheel',function(e){e.preventDefault();\n",
    "var k=e.deltaY<0?1.2:1/1.2,mx=e.clientX,my=e.clientY;\n",
    "tx=mx-k*(mx-tx);ty=my-k*(my-ty);s*=k;draw();},{passive:false});\n",
    "var drag=false,lx=0,ly=0;\n",
    "svg.addEventListener('pointerdown',function(e){drag=true;lx=e.clientX;\n",
    "ly=e.clientY;svg.style.cursor='grabbing';});\n",
    "window.addEventListener('pointerup',function(){drag=false;\n",
    "svg.style.cursor='grab';});\n",
    "svg.addEventListener('pointermove',function(e){\n",
    "if(drag){tx+=e.clientX-lx;ty+=e.clientY-ly;lx=e.clientX;ly=e.clientY;\n",
    "draw();}else{var t=e.target;\n",
    "if(t.classList&&t.classList.contains('pt')){tip.style.display='block';\n",
    "tip.textContent=(+t.dataset.lat).toFixed(5)+', '+\n",
    "(+t.dataset.lon).toFixed(5);\n",
    "tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY+12)+'px';}\n",
    "else{tip.style.display='none';}}});\n",
    "document.getElementById('in').onclick=function(){\n",
    "tx=svg.clientWidth/2;ty=svg.clientHeight/2;s*=1.4;draw();};\n",
    "document.getElementById('out').onclick=function(){\n",
    "tx=svg.clientWidth/2;ty=svg.clientHeight/2;s/=1.4;draw();};\n",
    "window.addEventListener('resize',function(){fit();});\n",
    "fit();\n</script></body></html>"
  )
}

#' @noRd
fmt <- function(x) {
  format(as.numeric(x), scientific = FALSE, trim = TRUE, digits = 12)
}

#' @noRd
esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

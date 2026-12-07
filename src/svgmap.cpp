// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// A map specification drawn as one self-contained HTML document (svgmap.h).
#include "svgmap.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "ptwkt.h"

namespace svgmap {

namespace {

std::string esc(const std::string &s) {
  std::string r;
  r.reserve(s.size());
  for (char c : s) {
    switch (c) {
    case '&': r += "&amp;"; break;
    case '<': r += "&lt;"; break;
    case '>': r += "&gt;"; break;
    default: r += c;
    }
  }
  return r;
}

// a screen coordinate to 15 significant digits: log and tan of another libm
// (MSVC on arm64) can differ in the last bit, and the 16th and 17th digits of
// a position on a 256-unit map are far below anything drawn
std::string px(double x) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.15g", x);
  return ptwkt::num(std::strtod(buf, nullptr));
}

} // namespace

pt merc(double lon, double lat) {
  const double r = lat * 3.14159265358979323846 / 180.0;
  return {256.0 * (lon + 180.0) / 360.0,
          256.0 * (0.5 - std::log(std::tan(3.14159265358979323846 / 4.0 + r / 2.0)) /
                            (2.0 * 3.14159265358979323846))};
}

std::string html(const double *lon, const double *lat, std::size_t n,
                 const std::string &title, double radius) {
  std::string circles;
  std::size_t kept = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(lon[i]) || !std::isfinite(lat[i])) continue;
    const pt m = merc(lon[i], lat[i]);
    circles += "<circle class=\"pt\" data-x=\"" + px(m.x) +
               "\" data-y=\"" + px(m.y) + "\" data-lon=\"" +
               ptwkt::num(lon[i]) + "\" data-lat=\"" + ptwkt::num(lat[i]) +
               "\"></circle>";
    ++kept;
  }

  std::string h;
  h.reserve(circles.size() + 4096);
  h += "<!DOCTYPE html>\n<html><head><meta charset=\"utf-8\"><title>";
  h += esc(title);
  h += "</title>\n<style>";
  h += "html,body{margin:0;height:100%;font:13px system-ui,sans-serif}";
  h += "#wrap{position:relative;height:100%;overflow:hidden;background:#f4f4f2}";
  h += "svg{display:block;cursor:grab;touch-action:none}";
  h += "circle.pt{fill:#b3261e;fill-opacity:.55;stroke:#7a1a14;stroke-width:.5}";
  h += "#bar{position:absolute;left:8px;top:8px;background:#fff;";
  h += "border:1px solid #ccc;border-radius:4px;padding:4px 6px}";
  h += "button{font:inherit;padding:1px 7px;margin:0 1px}";
  h += "#tip{position:absolute;background:#fff;border:1px solid #999;";
  h += "padding:2px 5px;display:none;pointer-events:none;";
  h += "border-radius:3px;white-space:nowrap}";
  h += "</style></head><body><div id=\"wrap\">";
  h += "<div id=\"bar\"><button id=\"in\">+</button>";
  h += "<button id=\"out\">&minus;</button><span id=\"n\">";
  h += std::to_string(kept);
  h += " points</span></div>";
  h += "<svg id=\"m\" width=\"100%\" height=\"100%\"><g id=\"g\">";
  h += circles;
  h += "</g></svg><div id=\"tip\"></div></div><script>\n";
  h += "var g=document.getElementById('g'),svg=document.getElementById('m');\n";
  h += "var tip=document.getElementById('tip'),R=";
  h += ptwkt::num(radius);
  h += ";\nvar pts=g.querySelectorAll('circle'),s=1,tx=0,ty=0;\n";
  h += "function draw(){for(var i=0;i<pts.length;i++){var p=pts[i];\n";
  h += "p.setAttribute('cx',tx+s*(+p.dataset.x));\n";
  h += "p.setAttribute('cy',ty+s*(+p.dataset.y));\n";
  h += "p.setAttribute('r',R);}}\n";
  h += "function fit(){if(!pts.length)return;var w=svg.clientWidth,";
  h += "h=svg.clientHeight,ax=1e9,bx=-1e9,ay=1e9,by=-1e9;\n";
  h += "for(var i=0;i<pts.length;i++){var x=+pts[i].dataset.x,";
  h += "y=+pts[i].dataset.y;\n";
  h += "if(x<ax)ax=x;if(x>bx)bx=x;if(y<ay)ay=y;if(y>by)by=y;}\n";
  h += "var dx=Math.max(bx-ax,1e-6),dy=Math.max(by-ay,1e-6);\n";
  h += "s=0.8*Math.min(w/dx,h/dy);tx=w/2-s*(ax+bx)/2;ty=h/2-s*(ay+by)/2;\n";
  h += "draw();}\n";
  h += "svg.addEventListener('wheel',function(e){e.preventDefault();\n";
  h += "var k=e.deltaY<0?1.2:1/1.2,mx=e.clientX,my=e.clientY;\n";
  h += "tx=mx-k*(mx-tx);ty=my-k*(my-ty);s*=k;draw();},{passive:false});\n";
  h += "var drag=false,lx=0,ly=0;\n";
  h += "svg.addEventListener('pointerdown',function(e){drag=true;lx=e.clientX;\n";
  h += "ly=e.clientY;svg.style.cursor='grabbing';});\n";
  h += "window.addEventListener('pointerup',function(){drag=false;\n";
  h += "svg.style.cursor='grab';});\n";
  h += "svg.addEventListener('pointermove',function(e){\n";
  h += "if(drag){tx+=e.clientX-lx;ty+=e.clientY-ly;lx=e.clientX;ly=e.clientY;\n";
  h += "draw();}else{var t=e.target;\n";
  h += "if(t.classList&&t.classList.contains('pt')){tip.style.display='block';\n";
  h += "tip.textContent=(+t.dataset.lat).toFixed(5)+', '+\n";
  h += "(+t.dataset.lon).toFixed(5);\n";
  h += "tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY+12)+'px';}\n";
  h += "else{tip.style.display='none';}}});\n";
  h += "document.getElementById('in').onclick=function(){\n";
  h += "tx=svg.clientWidth/2;ty=svg.clientHeight/2;s*=1.4;draw();};\n";
  h += "document.getElementById('out').onclick=function(){\n";
  h += "tx=svg.clientWidth/2;ty=svg.clientHeight/2;s/=1.4;draw();};\n";
  h += "window.addEventListener('resize',function(){fit();});\n";
  h += "fit();\n</script></body></html>";
  return h;
}

} // namespace svgmap

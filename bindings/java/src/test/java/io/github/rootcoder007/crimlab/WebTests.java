// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
package io.github.rootcoder007.crimlab;

import com.sun.net.httpserver.HttpServer;
import java.io.IOException;
import java.io.OutputStream;
import java.net.InetSocketAddress;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

/** The network clients: saved answers, a fetcher of the test's, a server on this machine. */
final class WebTests {
  private WebTests() {}

  private static final String WDS =
      "{\"status\":\"SUCCESS\",\"object\":\"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip\"}";

  private static int bad = 0;

  private static void ck(String what, boolean ok) {
    if (!ok) {
      bad++;
      System.out.println("FAIL " + what);
    }
  }

  private static void send(com.sun.net.httpserver.HttpExchange x, int code, String loc, byte[] b) throws IOException {
    if (loc != null) x.getResponseHeaders().add("Location", loc);
    x.sendResponseHeaders(code, b.length == 0 ? -1 : b.length);
    try (OutputStream o = x.getResponseBody()) {
      o.write(b);
    }
  }

  static int run() throws IOException {
    String q = "{\"pid\":\"35-10-0177-01\",\"resp\":[{\"code\":200,\"body\":" + Web.json(WDS) + "}]}";
    String want = "\"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip\"";
    ck("scres saved", Crimlab.jrun("scres", q).equals(want));
    var old = Web.fetcher;
    try {
      Web.fetcher = r -> "{\"code\":200,\"body\":" + Web.json(WDS) + "}";
      ck("scres fetcher", Crimlab.jrun("scres", "{\"pid\":35100177}").equals(want));
      Web.fetcher = r -> "{\"code\":404}";
      try {
        Crimlab.jrun("ckanres", "{\"portal\":\"https://data.ontario.ca\",\"id\":\"a\"}");
        ck("404 refused", false);
      } catch (IllegalArgumentException e) {
        ck("404 " + e.getMessage(), e.getMessage().contains("does not serve the dataset `a` (404)"));
      }
    } finally {
      Web.fetcher = old;
    }
    HttpServer s = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
    s.createContext("/", x -> {
      switch (x.getRequestURI().getPath()) {
        case "/redir" -> send(x, 302, "/wds", new byte[0]);
        case "/away" -> send(x, 302, "http://example.invalid/wds", new byte[0]);
        case "/big" -> send(x, 200, null, new byte[5000]);
        case "/ua" -> send(x, 200, null, x.getRequestHeaders().getFirst("User-Agent").getBytes(StandardCharsets.UTF_8));
        default -> send(x, 200, null, WDS.getBytes(StandardCharsets.UTF_8));
      }
    });
    s.start();
    try {
      String u = "http://127.0.0.1:" + s.getAddress().getPort();
      String h = ",\"hdr\":{\"User-Agent\":\"crimlab/test\"},\"wait\":5,\"max\":1000000";
      String a = Web.fetch("{\"url\":\"" + u + "/redir\"" + h + "}");
      ck("redirect " + a, a.contains("\"code\":200") && a.contains("SUCCESS"));
      a = Web.fetch("{\"url\":\"" + u + "/away\"" + h + "}");
      ck("away " + a, a.contains("another server refused"));
      a = Web.fetch("{\"url\":\"" + u + "/redir\"" + h + ",\"redir\":0}");
      ck("no redirect " + a, a.contains("\"code\":302"));
      a = Web.fetch("{\"url\":\"" + u + "/big\"" + h.replace("1000000", "1000") + "}");
      ck("cap " + a, a.contains("larger than the 1000 bytes"));
      a = Web.fetch("{\"url\":\"" + u + "/ua\"" + h + "}");
      ck("user agent " + a, a.contains("\"body\":\"crimlab/test\""));
      Path d = Files.createTempDirectory("clweb").resolve("t.json");
      String r = Crimlab.jrun("srcget", "{\"url\":\"" + u + "/wds\",\"dest\":" + Web.json(d.toString()) + "}");
      ck("srcget " + r, Files.readString(d).equals(WDS) && r.contains("\"bytes\":" + WDS.length()));
    } finally {
      s.stop(0);
    }
    if ("1".equals(System.getenv("CRIMLAB_NET"))) {
      ck("net scres", Crimlab.jrun("scres", "{\"pid\":\"35-10-0177-01\"}").startsWith("\"https://www150.statcan.gc.ca/"));
    }
    return bad;
  }
}

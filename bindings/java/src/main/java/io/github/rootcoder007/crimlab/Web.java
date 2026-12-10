// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
package io.github.rootcoder007.crimlab;

import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.net.http.HttpTimeoutException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.function.Function;

/**
 * The network clients of the R package ({@code ckanres}, {@code odtab}, {@code fbiget}, ...). The
 * request each makes and the reading of each answer are the kernels' ({@code cli/jweb.inc}); when
 * a client asks for a request, {@link Crimlab#jrun} fetches it with {@link #fetcher()} and calls
 * the client again with the answers so far, until its result. The fetcher is {@link #fetch}, by
 * {@code java.net.http}: https unless the address is http, certificates and host names verified
 * (the JDK's), redirects followed here only to the same host and never from https to http, the
 * whole request within its {@code wait}, the body cut at its {@code max}, the client's
 * User-Agent and no other header of ours, no cookies, no cache. Answers saved before go in the
 * arguments as {@code "resp"}.
 */
public final class Web {
  private Web() {}

  // set only through fetcher(Function): no field open to every class
  private static volatile Function<String, String> fetcher = Web::fetch;

  /**
   * The function that answers one request (a JSON object: url, hdr, wait, max, redir, head, dest)
   * with its answer (a JSON object: code, body, loc, after, err, tmo); {@link #fetch} unless set
   * to another.
   *
   * @return the fetcher in use
   */
  public static Function<String, String> fetcher() {
    return fetcher;
  }

  /**
   * Sets the fetcher (for a proxy, saved answers or a test); null restores {@link #fetch}.
   *
   * @param f the new fetcher, or null
   */
  public static void fetcher(Function<String, String> f) {
    fetcher = f != null ? f : Web::fetch;
  }

  private static boolean same(String a, String b) {
    return a.equals(b) || ("www." + a).equals(b) || a.equals("www." + b);
  }

  /**
   * One request fetched with {@code java.net.http}.
   *
   * @param req the request, a JSON object
   * @return the answer, a JSON object
   */
  public static String fetch(String req) {
    Map<String, Object> q = obj(new Rd(req).val());
    String url = (String) q.get("url");
    double wait = num(q.get("wait"), 60), max = num(q.get("max"), 67108864);
    int hops = (int) num(q.get("redir"), 5);
    boolean head = Boolean.TRUE.equals(q.get("head"));
    String dest = (String) q.get("dest");
    Map<String, Object> a = new LinkedHashMap<>();
    a.put("url", url);
    long end = System.nanoTime() + (long) (wait * 1e9);
    HttpClient c = HttpClient.newBuilder().followRedirects(HttpClient.Redirect.NEVER).build();
    for (int hop = 0; ; hop++) {
      URI u;
      try {
        u = new URI(url);
      } catch (Exception e) {
        return fail(a, "not an address the transport can ask: " + url, false);
      }
      String sc = u.getScheme() == null ? "" : u.getScheme().toLowerCase(Locale.ROOT);
      if (!sc.equals("https") && !sc.equals("http")) {
        return fail(a, "not an address the transport can ask: " + url, false);
      }
      long left = end - System.nanoTime();
      if (left <= 0) return fail(a, "timed out", true);
      HttpRequest.Builder b =
          HttpRequest.newBuilder(u)
              .timeout(Duration.ofNanos(left))
              .method(head ? "HEAD" : "GET", HttpRequest.BodyPublishers.noBody());
      for (Map.Entry<String, Object> h : obj(q.get("hdr")).entrySet()) {
        b.header(h.getKey(), String.valueOf(h.getValue()));
      }
      HttpResponse<InputStream> r;
      try {
        r = c.send(b.build(), HttpResponse.BodyHandlers.ofInputStream());
      } catch (HttpTimeoutException e) {
        return fail(a, "timed out", true);
      } catch (IOException e) {
        return fail(a, String.valueOf(e.getMessage()), false);
      } catch (InterruptedException e) {
        Thread.currentThread().interrupt();
        return fail(a, "interrupted", false);
      }
      int code = r.statusCode();
      String loc = r.headers().firstValue("location").orElse(null);
      if (code >= 300 && code < 400 && code != 304 && loc != null && hops > 0) {
        try {
          r.body().close();
        } catch (IOException e) {
          // nothing more is read from it
        }
        URI n = u.resolve(loc);
        String ns = n.getScheme() == null ? "" : n.getScheme().toLowerCase(Locale.ROOT);
        if (hop >= hops) return fail(a, "more than " + hops + " redirects", false);
        if (sc.equals("https") && !ns.equals("https")) {
          return fail(a, "a redirect from https:// to " + n + " refused", false);
        }
        String h0 = u.getHost() == null ? "" : u.getHost().toLowerCase(Locale.ROOT);
        String h1 = n.getHost() == null ? "" : n.getHost().toLowerCase(Locale.ROOT);
        if (!same(h0, h1)) return fail(a, "a redirect to another server refused: " + n, false);
        url = n.toString();
        continue;
      }
      long got = 0;
      byte[] buf = new byte[65536];
      try (InputStream in = r.body();
          OutputStream out =
              dest != null ? Files.newOutputStream(Path.of(dest)) : new java.io.ByteArrayOutputStream()) {
        for (int k; (k = in.read(buf)) > 0; ) {
          got += k;
          if (got > max) return fail(a, "the answer is larger than the " + (long) max + " bytes allowed", false);
          out.write(buf, 0, k);
        }
        if (dest == null) {
          a.put("body", ((java.io.ByteArrayOutputStream) out).toString(StandardCharsets.UTF_8));
        }
      } catch (HttpTimeoutException e) {
        return fail(a, "timed out", true);
      } catch (IOException e) {
        return fail(a, dest != null && got == 0 ? "cannot open destfile '" + dest + "'" : String.valueOf(e.getMessage()), false);
      }
      a.put("code", (double) code);
      if (loc != null) a.put("loc", loc);
      r.headers().firstValue("retry-after").ifPresent(v -> a.put("after", v));
      return json(a);
    }
  }

  private static String fail(Map<String, Object> a, String m, boolean tmo) {
    a.put("err", m);
    if (tmo) a.put("tmo", Boolean.TRUE);
    return json(a);
  }

  /** The client {@code name} run to its result: {@code first} is its answer to {@code args}. */
  static String run(String name, String args, String first) {
    Object in0 = new Rd(args.isEmpty() ? "{}" : args).val();
    if (!(in0 instanceof Map)) throw new IllegalArgumentException(name + ": the arguments are not one JSON object.");
    Map<String, Object> in = obj(in0);
    List<Object> resp = new ArrayList<>();
    if (in.get("resp") instanceof List<?> l) resp.addAll(l);
    String out = first;
    for (int step = 0; step <= 10000; step++) {
      // only a request is parsed: a large result (odtab()) is not
      if (!out.startsWith("{\"_req\":")) return out;
      Object r = new Rd(out).val();
      if (!(r instanceof Map<?, ?> m) || m.size() != 1 || !(m.get("_req") instanceof Map)) return out;
      Map<String, Object> q = obj(m.get("_req"));
      double p = num(q.get("pause"), 0);
      if (p > 0) {
        try {
          Thread.sleep((long) (p * 1000));
        } catch (InterruptedException e) {
          Thread.currentThread().interrupt();
          throw new IllegalStateException(name + ": interrupted");
        }
      }
      resp.add(new Rd(fetcher.apply(json(q))).val());
      in.put("resp", resp);
      out = Crimlab.jrun1(name, json(in));
    }
    throw new IllegalArgumentException(name + ": more than 10000 requests.");
  }

  private static double num(Object o, double def) {
    return o instanceof Double d ? d : def;
  }

  @SuppressWarnings("unchecked")
  private static Map<String, Object> obj(Object o) {
    return o instanceof Map ? (Map<String, Object>) o : new LinkedHashMap<>();
  }

  // ---- JSON: what the requests and answers need, nothing more ----------

  static String json(Object o) {
    StringBuilder s = new StringBuilder();
    put(s, o);
    return s.toString();
  }

  private static void put(StringBuilder s, Object o) {
    if (o == null) {
      s.append("null");
    } else if (o instanceof String t) {
      s.append('"');
      for (int i = 0; i < t.length(); i++) {
        char ch = t.charAt(i);
        switch (ch) {
          case '"' -> s.append("\\\"");
          case '\\' -> s.append("\\\\");
          case '\n' -> s.append("\\n");
          case '\r' -> s.append("\\r");
          case '\t' -> s.append("\\t");
          default -> {
            if (ch < 0x20) {
              s.append(String.format(Locale.ROOT, "\\u%04x", (int) ch));
            } else {
              s.append(ch);
            }
          }
        }
      }
      s.append('"');
    } else if (o instanceof Double d) {
      if (d == Math.rint(d) && Math.abs(d) < 1e15) {
        s.append((long) (double) d);
      } else {
        s.append(d);
      }
    } else if (o instanceof Boolean b) {
      s.append(b);
    } else if (o instanceof Map<?, ?> m) {
      s.append('{');
      boolean f = true;
      for (Map.Entry<?, ?> e : m.entrySet()) {
        if (!f) s.append(',');
        f = false;
        put(s, String.valueOf(e.getKey()));
        s.append(':');
        put(s, e.getValue());
      }
      s.append('}');
    } else if (o instanceof List<?> l) {
      s.append('[');
      for (int i = 0; i < l.size(); i++) {
        if (i > 0) s.append(',');
        put(s, l.get(i));
      }
      s.append(']');
    } else {
      put(s, String.valueOf(o));
    }
  }

  /** A JSON reader: objects as maps (in order), arrays as lists, numbers as doubles. */
  private static final class Rd {
    private final String s;
    private int i;

    Rd(String s) {
      this.s = s;
    }

    private void ws() {
      while (i < s.length() && " \t\r\n".indexOf(s.charAt(i)) >= 0) i++;
    }

    private RuntimeException bad() {
      return new IllegalArgumentException("crimlab: JSON that cannot be read at " + i);
    }

    Object val() {
      ws();
      if (i >= s.length()) throw bad();
      char c = s.charAt(i);
      if (c == '{') {
        Map<String, Object> m = new LinkedHashMap<>();
        i++;
        ws();
        if (s.charAt(i) == '}') {
          i++;
          return m;
        }
        for (; ; ) {
          ws();
          String k = str();
          ws();
          if (s.charAt(i++) != ':') throw bad();
          m.put(k, val());
          ws();
          char e = s.charAt(i++);
          if (e == '}') return m;
          if (e != ',') throw bad();
        }
      }
      if (c == '[') {
        List<Object> l = new ArrayList<>();
        i++;
        ws();
        if (s.charAt(i) == ']') {
          i++;
          return l;
        }
        for (; ; ) {
          l.add(val());
          ws();
          char e = s.charAt(i++);
          if (e == ']') return l;
          if (e != ',') throw bad();
        }
      }
      if (c == '"') return str();
      if (s.startsWith("true", i)) {
        i += 4;
        return Boolean.TRUE;
      }
      if (s.startsWith("false", i)) {
        i += 5;
        return Boolean.FALSE;
      }
      if (s.startsWith("null", i)) {
        i += 4;
        return null;
      }
      int b = i;
      while (i < s.length() && "+-0123456789.eE".indexOf(s.charAt(i)) >= 0) i++;
      if (b == i) throw bad();
      return Double.parseDouble(s.substring(b, i));
    }

    private String str() {
      if (s.charAt(i++) != '"') throw bad();
      StringBuilder o = new StringBuilder();
      for (; ; ) {
        char c = s.charAt(i++);
        if (c == '"') return o.toString();
        if (c != '\\') {
          o.append(c);
          continue;
        }
        char e = s.charAt(i++);
        switch (e) {
          case 'n' -> o.append('\n');
          case 'r' -> o.append('\r');
          case 't' -> o.append('\t');
          case 'b' -> o.append('\b');
          case 'f' -> o.append('\f');
          case 'u' -> {
            o.append((char) Integer.parseInt(s.substring(i, i + 4), 16));
            i += 4;
          }
          default -> o.append(e);
        }
      }
    }
  }
}

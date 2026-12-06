/* Using libcrimlab the way one uses stdio: include the header, link the
 * library, call the functions, check the numbers.
 *
 * The same file compiles as C99 and as C++17, which is the point — the C ABI
 * is genuinely C, not C++ wearing an extern "C". Every expected value below is
 * computed by hand from the contract in src/crimlab.h.
 *
 *   cc      -std=c99   -I<prefix>/include/crimlab this.c -lcrimlab -lm
 *   c++     -std=c++17 -I<prefix>/include/crimlab this.c -lcrimlab
 */
#include <math.h>
#include <stdio.h>

#include <crimlab.h>

static int failures;

static void ok(const char *what, int cond) {
  printf("%-52s %s\n", what, cond ? "OK" : "FAILED");
  if (!cond) ++failures;
}

static int near(double a, double b, double tol) {
  const double d = a > b ? a - b : b - a;
  return d <= tol;
}

int main(void) {
  int rc;

  /* 1. clab_orrisk: the identity the header states, s*a + (1-s)*b == q,
        and the odds ratio (a/(1-a)) / (b/(1-b)). */
  {
    double a = 0, b = 0;
    rc = clab_orrisk(2.0, 0.3, 0.4, &a, &b);
    const double id = 0.4 * a + 0.6 * b;
    const double orr = (a / (1 - a)) / (b / (1 - b));
    printf("orrisk(orr=2, q=.3, s=.4) -> a=%.6f b=%.6f\n", a, b);
    ok("orrisk: s*a+(1-s)*b == q", rc == CLAB_OK && near(id, 0.3, 1e-12));
    ok("orrisk: the pair has the odds ratio asked for", near(orr, 2.0, 1e-12));
  }

  /* 2. clab_outtst: stop_rate is the weight share of those with q > t, and
        hit_rate their weighted mean guilt.
        q = {.2,.6,.9}, w = {1,1,2}, t = .5
        stop_rate = (1+2)/4 = .75 ; hit_rate = (1*.6 + 2*.9)/3 = .8 */
  {
    const double q[] = {0.2, 0.6, 0.9};
    const double w[] = {1.0, 1.0, 2.0};
    double stop = 0, hit = 0;
    rc = clab_outtst(q, w, 3, 0.5, &stop, &hit);
    printf("outtst -> stop_rate=%.6f hit_rate=%.6f\n", stop, hit);
    ok("outtst: stop_rate is the weight share above t", rc == CLAB_OK && near(stop, 0.75, 1e-12));
    ok("outtst: hit_rate is the weighted mean among them", near(hit, 0.8, 1e-12));
  }

  /* 3. clab_dspbm: cd = contact/pop, fd = force/contact, rd = force/pop. */
  {
    const double pop[] = {100, 200, 300};
    const double contact[] = {10, 30, 60};
    const double force[] = {5, 20, 50};
    double cd[3], fd[3], rd[3];
    rc = clab_dspbm(pop, contact, force, 3, 0, cd, fd, rd);
    printf("dspbm[1] vs ref 0 -> cd=%.6f fd=%.6f rd=%.6f\n", cd[1], fd[1], rd[1]);
    /* "all against group ref": the outputs are ratios to the reference group,
       not raw rates. ref: 10/100 = .10 and 5/10 = .5; group 1: 30/200 = .15
       and 20/30 = .6667, so cd = .15/.10 = 1.5 and fd = (.6667)/.5 = 1.3333. */
    ok("dspbm: cd is the contact ratio to ref", rc == CLAB_OK && near(cd[1], 1.5, 1e-12));
    ok("dspbm: fd is the force-per-contact ratio to ref",
       near(fd[1], (20.0 / 30.0) / (5.0 / 10.0), 1e-12));
    ok("dspbm: rd = cd * fd", near(rd[1], cd[1] * fd[1], 1e-12));
    ok("dspbm: the reference group is 1 by construction",
       near(cd[0], 1.0, 1e-12) && near(fd[0], 1.0, 1e-12));
  }

  /* 4. clab_cllr: ratios of 1 everywhere is the reference system, CLLR = 1. */
  {
    const double same[] = {1.0, 1.0};
    const double diff[] = {1.0, 1.0};
    double cllr = -1;
    rc = clab_cllr(same, 2, diff, 2, &cllr);
    printf("cllr(all ratios 1) -> %.6f\n", cllr);
    ok("cllr: an uninformative system scores 1", rc == CLAB_OK && near(cllr, 1.0, 1e-12));
  }

  /* 5. A domain error is a code, and its words come from the library. */
  {
    double a = 0, b = 0;
    rc = clab_orrisk(2.0, 0.3, 1.5, &a, &b);
    printf("orrisk(s=1.5) -> %d (%s)\n", rc, clab_strerror(rc));
    ok("a bad argument is a code, not a longjmp", rc == CLAB_EDOM);
    ok("clab_strerror gives words", clab_strerror(rc) && clab_strerror(rc)[0]);
  }

  printf("\n%s\n", failures ? "FAILURES" : "the statistical kernels run from plain C/C++");
  return failures ? 1 : 0;
}
// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of forensic voice comparison (Morrison et al. 2020, Handbook of
// Forensic Statistics ch. 20) and of shoeprint images (Wiesner et al.
// 2020, ch. 17). note: declared here while the branch is open; at
// integration these declarations move into crimlab.h.
#ifndef CLAB_SGNL_H
#define CLAB_SGNL_H

#ifdef __cplusplus
extern "C" {
#endif

/* In-place radix-2 FFT of n complex values (re, im), n a power of 2;
 * inv != 0: the unnormalised inverse, as R's fft(inverse = TRUE).
 * CLAB_EARG when n is not a power of 2. */
int clab_fft(double *re, double *im, int n, int inv);

/* A RIFF/WAVE file held in memory (b, n bytes). info: [0] sampling rate
 * (Hz), [1] channels, [2] bits per sample, [3] encoding (1 integer PCM,
 * 3 IEEE float), [4] frames (samples per channel). With x NULL only info
 * is filled; else x (info[4] values) gets the mono signal: the mean over
 * channels of each sample scaled to [-1, 1) (8-bit unsigned: (v - 128) /
 * 128; 16, 24, 32-bit signed: v / 2^(bits - 1); floats as stored). why:
 * 0 or the reason of CLAB_EDOM: 1 not RIFF/WAVE, 2 no fmt chunk, 3 an
 * encoding other than PCM or float, 4 bits not 8/16/24/32 (PCM) or 32/64
 * (float), 5 no data chunk, 6 truncated, 7 no channels or no rate. */
int clab_wavrd(const unsigned char *b, long long n, double *x, double *info, int *why);

/* Framed power spectra of x (n values): pre-emphasis y_0 = x_0, y_t =
 * x_t - pre x_(t-1); frames f = 0..nf-1 of len values from f * hop,
 * nf = 1 + (n - len) / hop (the caller checks n >= len); each frame times
 * the Hamming window w_i = 0.54 - 0.46 cos(2 pi i / (len - 1)), zero
 * padded to nfft (a power of 2 >= len); P (nf by nfft / 2 + 1, column
 * major) gets |X_k|^2, k = 0..nfft/2. win (len) gets the window. CLAB_EARG
 * for bad sizes; CLAB_EDOM for a value that is not finite. */
int clab_spgrm(const double *x, long long n, int len, int hop, int nfft, double pre, double *P, double *win);

/* Mel-frequency cepstral coefficients from framed power spectra P (nf by
 * nb = nfft / 2 + 1, column major, bin k at k * rate / nfft Hz). nfilt
 * triangular filters with edges equally spaced on the mel scale
 * m(f) = 2595 log10(1 + f / 700) from flo to fhi (fb, nfilt by nb, gets
 * their weights); log filter energies (natural log, energies floored at
 * 1e-300; lE, nf by nfilt); orthonormal DCT-II, coefficients 1..ncep
 * (ncep < nfilt; c0 dropped); deltas (ord >= 1) and double deltas
 * (ord = 2) by the regression slope over +-k frames, the end frames
 * repeated. out: nf by ncep * (1 + ord). CLAB_EARG for bad sizes or
 * band; CLAB_EDOM for a power that is negative or not finite. */
int clab_mfccx(const double *P, int nf, int nb, double rate, int nfilt, double flo, double fhi, int ncep, int k,
               int ord, double *out, double *fb, double *lE);

/* Voice activity by RMS amplitude: frames as clab_spgrm (no window, no
 * pre-emphasis); db[f] = 20 log10(rms_f / max rms) (-Inf for a silent
 * frame), keep[f] = db[f] >= thr (thr <= 0). nf = 1 + (n - len) / hop.
 * CLAB_EARG for bad sizes; CLAB_EDOM for a value not finite or a signal
 * that is silent throughout. */
int clab_vadrm(const double *x, long long n, int len, int hop, double thr, double *db, int *keep);

/* Cepstral normalisation of x (n frames by d dimensions, column major)
 * into out, per dimension over a window of win frames centred on the
 * frame (truncated at the ends; win = 0: the whole recording): mthd 0
 * mean subtraction (CMS), 1 mean and variance normalisation (CMVN,
 * divisor the window size), 2 feature warping to N(0, 1): the mid-rank
 * r of the value among the N window values, out = qnorm((r - 1/2) / N).
 * CLAB_EARG for bad sizes or an even win; CLAB_EDOM for a value not
 * finite or (CMVN) a window with no variation. */
int clab_cepnm(const double *x, int n, int d, int mthd, int win, double *out);

/* i-vectors (Dehak et al. 2011; Handbook of Forensic Statistics app. 20A).
 * UBM: G weights w, means mu and variances v (G by M, column major,
 * diagonal covariances). Recordings: X (nt by M frames, column major),
 * recording j = rows off[j]..off[j + 1] - 1, j < J. T (G M by R, row
 * g * M + m) trained by maxit EM iterations from standard normal draws of
 * R's generator set by seed (column major), each followed (md != 0) by
 * the minimum-divergence step T_g <- T_g Q, Q Q' = mean of E[phi phi'];
 * iv (J by R) the posterior means with the final T. With maxit = 0 and
 * init != 0, T is taken as given (extraction only). CLAB_EARG for bad
 * sizes; CLAB_EDOM for a value not finite, a weight or variance not
 * positive, or a singular step. */
int clab_ivtrn(const double *w, const double *mu, const double *v, int G, int M, const double *X, long long nt,
               const long long *off, int J, int R, int maxit, int md, int seed, int init, double *T, double *iv);

/* Canonical linear discriminant functions: x (n by p, column major),
 * groups grp (0..S-1, each with a row; n > S). Sw = within-group SSCP /
 * (n - S), Sb = sum_s n_s (m_s - m)(m_s - m)' / (S - 1), m the overall
 * mean. W (p by k) the first k solutions of Sb v = lambda Sw v scaled to
 * v' Sw v = 1 (sign: the largest component of the symmetric problem's
 * vector positive), ev (k) the lambda, decreasing; ctr (p) = m.
 * k <= min(p, S - 1). CLAB_EARG for bad sizes; CLAB_EDOM for values not
 * finite or Sw not positive definite. */
int clab_cldfr(const double *x, int n, int p, const int *grp, int S, int k, double *W, double *ev, double *ctr);

/* Two-covariance PLDA. clab_pldafit: from x (n by p, column major) of S
 * speakers (grp 0..S-1, every speaker with a row, n > S): mu = mean of
 * the speaker means, Sw = pooled within-speaker covariance (divisor
 * n - S), Sb = covariance of the speaker means (divisor S - 1).
 * clab_pldalr: for m pairs (rows of vq, vk; m by p) the natural log
 * likelihood ratio log N([vq; vk]; [mu; mu], [[Sw+Sb, Sb], [Sb, Sw+Sb]])
 * - log N(vq; mu, Sw+Sb) - log N(vk; mu, Sw+Sb) (Handbook of Forensic
 * Statistics eq. 20.17). CLAB_EARG for bad sizes; CLAB_EDOM for values
 * not finite or covariances not positive definite. */
int clab_pldafit(const double *x, int n, int p, const int *grp, int S, double *mu, double *Sw, double *Sb);
int clab_pldalr(const double *mu, const double *Sw, const double *Sb, int p, const double *vq, const double *vk,
                int m, double *llr);

/* A PGM or PPM image held in memory (b, n bytes): P2/P5 grey, P3/P6
 * colour, ASCII or binary, maxval up to 65535 (two bytes big-endian
 * above 255). info: [0] width, [1] height, [2] maxval, [3] channels.
 * With img NULL only info; else img (height by width, column major, row
 * 0 the top row of the file) gets grey values in [0, 1]: v / maxval, or
 * (0.299 R + 0.587 G + 0.114 B) / maxval for colour. why: 0 or the
 * reason of CLAB_EDOM: 1 not a PNM file, 2 PBM or PAM (P1, P4, P7), 3 a
 * bad header, 4 too few values (truncated), 5 a value above maxval. */
int clab_pnmrd(const unsigned char *b, long long n, double *img, double *info, int *why);

/* Shoeprint preprocessing (Handbook of Forensic Statistics sec. 17.7.1)
 * of a grey image I (h by w, values in [0, 1]): inversion (inv 1, 0, or
 * -1: when the median is above the mid-range), contrast (mthd 0 none, 1
 * global: one block, 2 local: blocks of blk pixels, Gaussian
 * interpolation of the block limits with length L), then the Gaussian
 * filter (sig > 0) and Laplacian sharpening I - lap * Lap(I) in the order
 * ord (0 Gaussian first, 1 Laplacian first); out clipped to [0, 1]; lo
 * and hi the brightness maps I- and I+; invd whether inverted. CLAB_EARG
 * for bad settings; CLAB_EDOM for a value outside [0, 1] or L too small
 * for the blocks. */
int clab_shprep(const double *I, int h, int w, int inv, int mthd, int blk, double dmin, double L, double sig,
                double lap, int ord, double *out, double *lo, double *hi, int *invd);

/* Global threshold of a grey image I (N values in [0, 1]) on the grey
 * levels i = floor(255 I) + 1 (1..256): mthd 0 minimum cross entropy (Li
 * and Lee 1993): t minimising -sum_(i<t) i h_i log mu1(t) - sum_(i>=t)
 * i h_i log mu2(t), mu1, mu2 the mean levels below and from t; mthd 1
 * Otsu (1979): t maximising w1 w2 (mu1 - mu2)^2. t in 2..256 with both
 * classes non-empty, the smallest on ties; crit (255 values, t = 2..256)
 * the criterion (NaN where a class is empty); bin[k] = level >= t;
 * *thr = (t - 1) / 255. CLAB_EARG for bad sizes; CLAB_EDOM for a value
 * outside [0, 1] or an image of one grey level. */
int clab_thrbin(const double *I, long long N, int mthd, int *bin, double *crit, double *thr);

/* Connected regions of the white pixels of bin (h by w, column major,
 * non-zero white), conn 4 or 8: lab (h by w) gets 0 for black and 1..K
 * for the regions, numbered in the order of their first pixel in column
 * major order; *K their number. CLAB_EARG for bad sizes or conn. */
int clab_cclab(const int *bin, int h, int w, int conn, int *lab, int *K);
/* Statistics of the regions 1..K of lab: st (K by 9, column major):
 * area (pixels), centroid row and column, first and last row and column
 * (0-based), area of the convex hull of the pixel squares, solidity =
 * area / hull area. CLAB_EARG for a label outside 0..K. */
int clab_ccstat(const int *lab, int h, int w, int K, double *st);

/* Single-linkage clusters of the regions 1..K of lab (h by w): the
 * distance of two regions is the least Euclidean distance between their
 * pixel centres; the minimum spanning tree by Prim's algorithm (mst,
 * K - 1 rows by 3, column major: the two regions (1-based) and the
 * length, in the order added); clusters are the components joined by
 * edges shorter than the cut *hc: given (finite, > 0) or, when NaN, the
 * midpoint of the largest gap between consecutive sorted edge lengths
 * (with fewer than 2 edges no cut: every region alone, *hc = 0). memb
 * (K) the cluster of each region, 1.. in order of the lowest region.
 * CLAB_EARG for bad sizes or labels. */
int clab_rgsl(const int *lab, int h, int w, int K, double *hc, int *memb, double *mst);

/* Candidates for accidentals (Handbook of Forensic Statistics sec.
 * 17.7.3): each region 1..K of lab (h by w) is compared with its element
 * shape (shape 0: the convex hull of its pixel squares; 1: the ellipse
 * (p - m)' S^-1 (p - m) <= 4 of its centroid m and second moments S of
 * the pixel squares, S = covariance of the centres + I / 12). Black pixels
 * inside the shape are "missing" (typ 1), region pixels outside it
 * "excess" (typ 2); their 8-connected groups of at least minpx pixels,
 * per region and type, are the candidates: cand (h by w) gets 1..nc (0
 * elsewhere; a black pixel inside two shapes goes to the first region),
 * typ and own (h by w) the type and the region of each candidate pixel.
 * clab_shaccst: per candidate (st, nc by 7): region, type, area,
 * centroid row and column (0-based), orientation of the principal axis in
 * degrees (-90, 90], counter-clockwise from the image rows with the image
 * y axis upwards, and elongation sqrt(l1 / l2) of the moments of the
 * pixel squares. CLAB_EARG for bad sizes or labels. */
int clab_shacc(const int *lab, int h, int w, int K, int shape, int minpx, int *cand, int *typ, int *own, int *nc);
int clab_shaccst(const int *cand, const int *typ, const int *own, int h, int w, int nc, double *st);

/* Circular correlation surfaces of two images a and b (h by w each, h
 * and w powers of 2: the caller pads): mthd 0 normalised
 * cross-correlation, s(u, v) = sum_x (a(x) - abar)(b(x - (u, v)) - bbar) /
 * (h w sd_a sd_b) (sd with divisor h w): the Pearson correlation of a
 * with b shifted circularly by (u, v); mthd 1 phase-only correlation,
 * s = inverse DFT of A conj(B) / |A conj(B)| / (h w) (terms with
 * |A conj(B)| < 1e-12 max set to 0). s (h by w, column major) indexed
 * by the shift (u, v), u = 0..h-1, v = 0..w-1; pk[0..2] the peak value
 * and its shift (the first maximum in column major order). CLAB_EARG
 * for sizes not powers of 2; CLAB_EDOM for values not finite or a
 * constant image (NCC). */
int clab_phcorr(const double *a, const double *b, int h, int w, int mthd, double *s, double *pk);

/* Fourier-Mellin registration of two n by n images (n a power of 2), b
 * modelled as b(p) = a(T^-1 (p - t - c) + c), T = s R(theta), c = (n/2,
 * n/2), x the column and y the row: log(1 + |DFT|) of the Hann-windowed
 * centred images, resampled on na angles in [0, pi) by nr log-spaced
 * radii from 1 to n/2 - 1 (bilinear), phase-only correlated
 * (clab_phcorr); the peak refined by a parabola in each direction gives
 * theta = -u 180 / na degrees and s = exp(v log(n/2 - 1) / nr). For
 * theta and theta + 180, b is warped back, bw(p) = b(T (p - c) + c)
 * (bilinear, 0 where the source leaves the frame), both images are
 * centred by weighted means and multiplied by the same weight (support
 * of bw times the Hann window) and cross-correlated; the angle with the
 * higher normalised peak q is kept, the peak e refined by parabolas and
 * t = -T e. est: [0] theta in (-180, 180], [1] s, [2] [3] t (rows,
 * columns), [4] q, [5] the log-polar peak. na and nr powers of 2.
 * CLAB_EARG for bad sizes; CLAB_EDOM for values not finite or a
 * constant image. */
int clab_fmreg(const double *a, const double *b, int n, int na, int nr, double *est, double *bw);

/* A PNG image held in memory (b, n bytes): non-interlaced, colour types
 * 0 (grey, 1-16 bits), 2 (RGB, 8/16), 3 (palette, 1-8), 4 (grey+alpha,
 * 8/16), 6 (RGBA, 8/16). info: [0] width, [1] height, [2] bit depth,
 * [3] colour type. With img NULL only the chunks and CRCs are checked and
 * info filled; else img (height by width, column major, row 0 the top)
 * gets grey values in [0, 1]: v / (2^bits - 1), BT.601 luma 0.299 R +
 * 0.587 G + 0.114 B for colour and palette entries; alpha is ignored.
 * At most 2^25 pixels. why: 0 or the reason of CLAB_EDOM: 1 not a PNG,
 * 2 a truncated chunk or bad CRC, 3 a bad header or chunk order, 4
 * Adam7-interlaced, 5 more than 2^25 pixels, 6 bad zlib/DEFLATE data
 * (header, Huffman codes, length, Adler-32), 7 a bad filter type, 8 a
 * palette image without PLTE, 9 a palette index beyond the palette. */
int clab_pngrd(const unsigned char *b, long long n, double *img, double *info, int *why);

/* (more declarations above this line) */

#ifdef __cplusplus
}
#endif

#endif

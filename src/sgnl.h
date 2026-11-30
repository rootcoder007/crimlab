// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Kernels of forensic voice comparison (Morrison et al. 2021, Handbook of
// Forensic Statistics ch. 20) and of shoeprint images (Wiesner et al.
// 2021, ch. 17). note: declared here while the branch is open; at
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

/* (more declarations above this line) */

#ifdef __cplusplus
}
#endif

#endif

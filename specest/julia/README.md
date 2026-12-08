# specest/julia

Work in progress: test tools for the Julia implementation of the `specest` functions
(`FieldTrip.Specest` in the Julia package in `julia/FieldTrip`, see `julia/README.md`).
Unlike `preproc`, `specest` itself is not changed: there are no gateways and no
`'backend'` option. The Julia functions are only called by these tools, through
`ft_julia_call` (a synchronized copy of `preproc/private/ft_julia_call.m` in `private/`,
see `.github/scripts/synchronize-private.py`), and compared with the MATLAB originals.

Ported: `ft_specest_mtmfft`, `ft_specest_mtmconvol`, `ft_specest_wavelet`,
`ft_specest_neuvar`, `ft_specest_hilbert` and `ft_specest_irasa`
(`julia/FieldTrip/src/Specest/`: `mtmfft.jl`, `mtmconvol.jl`, `wavelet.jl`, `neuvar.jl`,
`hilbert.jl`, `irasa.jl`, the latter with the polyphase `resample` of
`FieldTrip.Preproc`; the toolbox
`dpss`, `window` and the window functions, and the private `sine_taper`, `alpha_taper`,
`adaptspec_dpss` and `qiinv` in `tapers.jl` and `adaptspec.jl`). The tests
`testReference` (MATLAB, identical) and `testReferenceJulia` in
`test/test_ft_specest_{mtmfft,mtmconvol,wavelet,neuvar,hilbert,irasa}.m` compare them with the
reference; both
are skipped without the Signal Processing Toolbox, and the Julia test without Mex.jl.

Agreement with the reference (relative to the largest value of each output): 1e-15 for
the single tapers (hanning, the windows, sine, alpha) and the wavelets; 1e-13 to 1e-12
with the dpss tapers (computed by inverse iteration, which amplifies rounding), also for
the outputs of `weightopt` 'qiinv'; 5e-13 with `polyorder` 1 (see below); 3e-7 for single
precision. `neuvar` agrees to 1e-14. `hilbert` with FIR filters agrees to 1e-14, with
Butterworth filters of order 2 to 3e-10, and with the default, Butterworth of order 4, to
about 1e-3 relative (3.5e-3 with a shifted time axis): the known ill-conditioning of the
Butterworth band-pass filter in transfer-function form with a low cutoff relative to the
sampling rate, see `preproc/julia/README.md`. `irasa` agrees to 2e-11 (the toolbox
`resample`, the FFT and the median over `hset`). The error status agrees in every case.

Not ported: `ft_specest_tfr` (convolution in the time domain, kept as the slow reference
for `mtmconvol`; decided 4 Dec 2026) and `ft_specest_fitparametric` (brainstorm's FOOOF).

- `specest_cases.m` defines the test cases (inputs with fixed random seeds, options as
  key-value pairs), including cases that give an error and edge cases of the data
  (`edge_` labels).
- `specest_runcase.m` runs one case with the MATLAB original or with Julia. For MATLAB
  it first clears the `persistent` variables of the function (the tapers of the previous
  call in `mtmfft` and `mtmconvol`), so that every case is computed from scratch.
- `specest_make_reference.m` runs all cases through the MATLAB originals and writes the
  reference data to `reference/matlab/<function>.mat` (ignored by git); with
  `'mode', 'verify'` it checks that the reference is reproducible.
- `specest_compare_reference.m` compares a backend with the reference, with tolerances
  or as a report (`'report', true`), like `preproc/julia/compare_with_reference.m`.

The reference is made with the Signal Processing Toolbox, which is required: `dpss` only
exists there (`external/signal/dpss_hack` interpolates precomputed tapers and sets the
eigenvalues to 1), and `window` and the window functions are taken from it as well.

    cd <fieldtrip>/specest/julia
    specest_make_reference
    specest_make_reference('mode', 'verify')
    specest_compare_reference([], 'ft_specest_mtmfft')                     % MATLAB, identical
    specest_compare_reference([], 'ft_specest_mtmfft', 'backend', 'julia', 'report', true)

`endtoend_specest.m` compares `ft_freqanalysis` with the MATLAB originals and with the
Julia functions, without changing either: a temporary folder (also the current folder,
because `ft_freqanalysis` puts specest at the front of the path) holds functions
`ft_specest_{mtmfft,mtmconvol,wavelet,hilbert,neuvar}` that call
`endtoend_specest_dispatch` (a renamed copy of `private/endtoend_specest_wrapper.m`, so
that there is one persistent mode and log), which calls a renamed copy of the original
(`orig_ft_specest_xxx`, with a link to `specest/private`; `wavelet` with `.'`, see below)
or the Julia function. Per configuration `ft_freqanalysis` runs with MATLAB, with Julia
(twice, the second is timed) and with both (every call compared and logged), and the
`freq` structures are compared. Use as

    endtoend_specest('dataset', '/path/to/Subject01.ds')

Findings in the MATLAB originals (the reference records the behaviour as it is):

- `ft_specest_mtmfft` with a variable number of tapers (`tapsmofrq` a vector) and the
  default `dimord` errors as soon as the number of tapers differs between frequencies
  (the array for the tapers is sized for the first frequency); only `'chan_freqtap'`
  works. `ft_freqanalysis` does not use this: it keeps only the first element of
  `cfg.tapsmofrq` for `mtmfft`.
- `ft_freqanalysis` passes the options `output` and `ntaper` to the `ft_specest_*`
  functions, which ignore them (`ft_getopt`).
- A column vector as data (N channels, one sample, with a scalar time axis) errors in all
  three functions (the sampling rate is NaN).
- `specest/private/ft_preproc_polyremoval.m` is an old copy of the `preproc` original (it
  takes `begsample`, `endsample` and `flag` positionally, and `flag` is false when it is
  not given, i.e. the time axis is not standardized). It is synchronized with
  `preproc/matlab/ft_preproc_polyremoval.m` in `.github/scripts/synchronize-private.py`,
  but the synchronization has not been run since the `preproc` original changed. The
  Julia code uses the standardized time axis (the default of `Preproc.polyremoval`,
  decided 4 Dec 2026), so for `polyorder` >= 1 it differs from MATLAB by the rounding of
  the unscaled fit (5e-13 relative in the cases). The `preproc` original takes the
  options as key-value pairs, so the calls in specest, which pass `begsample` and
  `endsample` positionally, would have to change with the synchronization.
- In `qiinv`, the frequencies near 0 and Nyquist (within the bandwidth `bp`) are fitted
  with a folded basis `hk`, the others with the unfolded basis `hk0` (`Qt0`, `R0`,
  `covb0`). In the `else` branch of the loop, `hk` is not reset to `hk0`, so the
  prediction `pred = hk*real(hmodel)` of the other frequencies uses the folded basis of
  the last folded frequency before them. `pred` only enters the residual variance
  `sigma2`, and with it the variances of the slope and curvature and their shrinkage
  factors `sr1` and `sr2`, so only `qispec` is affected, not `slope` and `quad`. If `bp`
  falls exactly on a frequency bin (e.g. an integer `tapsmofrq` with 1 s of data), that
  last folded frequency is at `bp`, where nothing is folded, and the effect is rounding;
  otherwise `qispec` changes by up to 0.1 to 0.2% (median 1e-5) relative (measured with
  the Julia port, `tapsmofrq` 3.3 and 4.7 on 1 s at 1000 Hz). The fix is `hk = hk0;` in
  that `else` branch. The Julia code has this fix (4 Dec 2026); JM fixes `qiinv.m` on the
  master branch. Until that reaches this branch, MATLAB and Julia differ by this amount
  for `weightopt` 'qiinv' with a bandwidth that is not on a frequency bin (none of the
  test cases). (The covariance
  `real(Ri*Ri.')` uses the transpose without conjugation of a complex basis; this is
  harmless, because the even and odd symmetry of the dpss tapers makes `R` real.)
- `ft_specest_irasa` with `taper` 'dpss' and `output` 'fractal' computes the tapers of
  the stretched data with the smoothing relative to the whole data (`nsmp`), those of the
  compressed data relative to the window (`windownsample`); without `ntaper` the default
  number of tapers is then too large for the compressed data and MATLAB gives an index
  error. JM has a fix in a PR to master (7 Dec 2026); the Julia code reproduces the
  current behaviour (with a clear error) until then. With `mfunc` 'none_mean' the
  returned `hset` is `[hset 1./hset]`, twice as long as the first dimension of the
  spectrum (JM looks into it); Julia does the same. An unknown `mfunc` gives an error
  at the start in Julia, at the end in MATLAB (the spectrum is undefined).
- The window functions in `external/signal` (e.g. `tukeywin`, `kaiser`, `blackmanharris`)
  differ slightly from those of the toolbox; the Julia code follows the toolbox, so with
  `external/signal` on the path the MATLAB and Julia outputs for these tapers differ
  slightly.

- `ft_specest_hilbert` with `edgeartnan` and a selection of `timeoi` indexes the spectrum
  with the sample numbers (`reqtimeboi = setdiff(timeboi, edgeartind)`) instead of the
  positions in `timeoi`, so the time axis of the spectrum is extended (with zeros) to the
  last sample number and the values are at the wrong positions; with `timeoi` 'all' the
  two coincide. The Julia code stores them at their positions in `timeoi` (decided
  4 Dec 2026); JM fixes the MATLAB code on master. Until then the case `edgeartnan_firws`
  differs from the reference and is left out of `testReferenceJulia`.
- The times of `ft_specest_mtmconvol` and `ft_specest_wavelet` for which the window does
  not fit in the data are NaN, by the criterion `timeboi >= N/2 & timeboi < ndatsample -
  N/2` (N the length of the window). Checked on 4 Dec 2026 against the window that the
  circular convolution actually uses: for `mtmconvol` (convolution with `fft(wavelet)`) it
  is correct and conservative by one sample at the end (and at the start if
  `timwin*fsample` is a bit larger than its rounded value). For `wavelet` (correlation with
  `conj(fft(wavelet))`, which shifts the window by one sample) a wavelet with an even
  number of samples and an even padded length gives a value at `b = N/2` that uses one
  sample before the start of the data (wrapped around: a zero with padding, the last data
  sample without), weighted by the edge of the Gaussian (about 1% of its peak). The
  difference is the direction of the offset of an even-length window: the convolution
  uses the samples `b-N/2+1 .. b+N/2`, the correlation `b-N/2 .. b+N/2-1` (for an odd
  padded length the latter shifts back by one); for an odd N both are centered and `>=`
  and `>` select the same samples. So `>=` is exact for `mtmconvol` and one sample too
  early for `wavelet`. Decided by JM (4 Dec 2026): `ft_specest_wavelet` should convolve,
  as `mtmconvol` does, i.e. `fft(wavelet,[],1).'` instead of `'` on line 179 (JM fixes
  this on master), and keep `>=`. The Julia `wavelet` does so; checked against a patched
  copy of the MATLAB function (only that change): all 25 cases agree to 1e-15 (8e-8 in
  single precision) with the same NaN pattern. Against the current reference the values
  differ by 2e-4 to 0.84 relative: for an even number of samples the output moves by one
  sample, a phase shift of 2*pi*f/fsample (largest near Nyquist; the power changes
  little). Neither is more accurate (the even-length wavelet is half a sample off center
  either way); the change is for consistency, and it changes `ft_freqanalysis` with
  `cfg.method = 'wavelet'` for those frequencies. `testReferenceJulia` of
  `test_ft_specest_wavelet` is skipped as long as `ft_specest_wavelet` still has `'`;
  after the fix delete `reference/matlab/ft_specest_wavelet.mat`, so that it is made
  again.
- `ft_specest_hilbert` calls the copy of `ft_preproc_bandpassfilter` in `specest/private`,
  which has the old positional signature (the filtering itself is the same as in
  `preproc/matlab`); the Julia code uses `FieldTrip.Preproc.bandpassfilter`.

- The sampling rate is computed as `fsample = 1./mean(diff(time))`, which for a time axis
  that is not exact in floating point is off in the last bit (300.00000000000006 for
  Subject01.ds at 300 Hz in MATLAB; MATLAB's blocked summation cannot be reproduced bit for
  bit). Numbers of samples that are whole numbers in exact arithmetic then fall just above
  or below a threshold: `ft_specest_neuvar` line 89 (`postpad = ceil((pad - dattime) *
  fsample)` is `ceil(1.3e-13)` = 1, one sample of padding where none is meant),
  `ft_specest_hilbert` lines 141-142 (`prepad`/`postpad`), and the NaN criterion of
  `ft_specest_mtmconvol` lines 306 and 347 and `ft_specest_wavelet` line 224 (`timwin *
  fsample` = 90.00000000000001, so the first sample where a window of 90 samples fits is
  NaN). The Julia code takes numbers of samples within a relative tolerance of 1e-9 of a
  whole number as that number (`_snap`, `_ceil`, `_floor`, `_reqtime` in `common.jl`;
  decided 4 Dec 2026), and JM makes the MATLAB code robust in the same way. With that
  tolerance in the MATLAB copies (`endtoend_specest` option `patchthresholds`, default
  true) the three cases on Subject01.ds agree to 1e-15; without it they differ by 1.7e-3
  (`neuvar`), 5.8e-4 (`hilbert` firws) and one NaN (`mtmconvol`, `t_ftimwin` 0.3 s).

Differences of the Julia implementation, by design:

- A variable number of tapers in `mtmfft` with the default `dimord` gives a clear error
  if the number of tapers differs between frequencies (decided 4 Dec 2026). MATLAB errors
  on the sizes of the arrays, or, if the first frequency has the most tapers, fills the
  missing tapers with zeros.
- The windows are limited to `hann`, `hamming`, `blackman`, `blackmanharris`, `tukeywin`
  and `kaiser` (besides `dpss`, `sine`, `sine_old`, `alpha` and `hanning`); other names
  that `window` accepts give an error.
- Data from which no sampling rate follows (fewer than 2 samples) gives an error with
  that reason; MATLAB errors later, with another message.

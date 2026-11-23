function [filt, B, A] = ft_preproc_bandpassfilter(dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype, dev, plotfiltresp, usefftfilt, varargin)

% FT_PREPROC_BANDPASSFILTER applies a band-pass filter to the data and thereby
% removes the spectral components in the data except for the ones in the
% specified frequency band.
%
% Use as
%   [filt] = ft_preproc_bandpassfilter(dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype, dev, plotfiltresp, usefftfilt)
% where
%   dat             data matrix (Nchans X Ntime)
%   Fs              sampling frequency in Hz
%   Fbp             frequency band, specified as [Fhp Flp] in Hz
%   order           optional filter order, default is 4 (but) or dependent on frequency band and data length (fir/firls)
%   type            optional filter type, can be
%                     'but'       Butterworth IIR filter (default)
%                     'firws'     FIR filter with windowed sinc
%                     'fir'       FIR filter using MATLAB fir1 function
%                     'firls'     FIR filter using MATLAB firls function (requires MATLAB Signal Processing Toolbox)
%                     'brickwall' frequency-domain filter using forward and inverse FFT
%   dir             optional filter direction, can be
%                     'onepass'                   forward filter only
%                     'onepass-reverse'           reverse filter only, i.e. backward in time
%                     'onepass-zerophase'         zero-phase forward filter with delay compensation (default for firws, linear-phase symmetric FIR only)
%                     'onepass-reverse-zerophase' zero-phase reverse filter with delay compensation
%                     'onepass-minphase'          minimum-phase converted forward filter (non-linear, only for firws)
%                     'twopass'                   zero-phase forward and reverse filter (default, except for firws)
%                     'twopass-reverse'           zero-phase reverse and forward filter
%                     'twopass-average'           average of the twopass and the twopass-reverse
%   instabilityfix  optional method to deal with filter instabilities
%                     'no'       only detect and give error (default)
%                     'reduce'   reduce the filter order
%                     'split'    split the filter in two lower-order filters, apply sequentially
%   df              optional transition width (only for firws)
%   wintype         optional window type (only for firws), can be
%                     'hamming' (default)    maximum passband deviation 0.0022 [0.22%], stopband attenuation -53dB
%                     'hann'                 maximum passband deviation 0.0063 [0.63%], stopband attenuation -44dB
%                     'blackman'             maximum passband deviation 0.0002 [0.02%], stopband attenuation -74dB
%                     'kaiser'
%   dev             optional max passband deviation/stopband attenuation (only for firws with kaiser window, default = 0.001 [0.1%, -60 dB])
%   plotfiltresp    optional, 'yes' or 'no', plot filter responses (only for firws, default = 'no')
%   usefftfilt      optional, 'yes' or 'no', use fftfilt instead of filter (only for firws, default = 'no')
%
% Note that a one- or two-pass filter has consequences for the strength of the
% filter, i.e. a two-pass filter with the same filter order will attenuate the signal
% twice as strong.
%
% Further note that the filter type 'brickwall' operates in the frequency domain,
% which may have severe issues. For instance, it is assumed that the time
% domain signal is periodic over the finite period of observation. In other words, 
% given that the FFT is performed on untapered data, substantial signal leakage
% may occur. Another issue pertains to 0/1 nature of the brick wall mask in the
% frequency domain. Particularly with short data segments, the frequency resolution
% will be low, and one should realise that frequency bins are widely spaced on short 
% time intervals, which has consequences for the low frequencies. In general, one 
% should be aware of the frequency bins' width, and how this interacts with the filter
% parameters. Only use this filter if you know what you are doing.
%
% If the data contains NaNs, these will affect the output. With an IIR
% filter, and/or with FFT-filtering, local NaNs will spread to the whole
% time series. With a FIR filter, local NaNs will spread locally, depending
% on the filter order.
%
% The optional trailing key-value pair 'backend' selects the implementation, which
% is either 'matlab' (default, the original implementation) or 'julia'. To specify
% it, all preceding input arguments have to be given (use [] for the defaults), e.g.
%   ft_preproc_bandpassfilter(dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype, dev, plotfiltresp, usefftfilt, 'backend', 'julia')
%
% See also PREPROC

% Copyright (c) 2003-2022, Robert Oostenveld, Arjen Stolk, Andreas Widmann,
% Jan-Mathijs Schoffelen
%
% This file is part of FieldTrip, see http://www.fieldtriptoolbox.org
% for the documentation and details.
%
%    FieldTrip is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.
%
%    FieldTrip is distributed in the hope that it will be useful,
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with FieldTrip. If not, see <http://www.gnu.org/licenses/>.
%
% $Id$

% THIS FILE IS GENERATED by preproc/julia/make_gateways.py, DO NOT EDIT. The original
% implementation is in preproc/matlab/ft_preproc_bandpassfilter.m

npos = nargin - numel(varargin);
switch npos
  case 0
    args = {};
  case 1
    args = {dat};
  case 2
    args = {dat, Fs};
  case 3
    args = {dat, Fs, Fbp};
  case 4
    args = {dat, Fs, Fbp, order};
  case 5
    args = {dat, Fs, Fbp, order, type};
  case 6
    args = {dat, Fs, Fbp, order, type, dir};
  case 7
    args = {dat, Fs, Fbp, order, type, dir, instabilityfix};
  case 8
    args = {dat, Fs, Fbp, order, type, dir, instabilityfix, df};
  case 9
    args = {dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype};
  case 10
    args = {dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype, dev};
  case 11
    args = {dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype, dev, plotfiltresp};
  case 12
    args = {dat, Fs, Fbp, order, type, dir, instabilityfix, df, wintype, dev, plotfiltresp, usefftfilt};
  otherwise
    error('FieldTrip:preproc:args', 'too many input arguments');
end

out = ft_preproc_dispatch('ft_preproc_bandpassfilter', args, varargin, nargout);
filt = out{1};
if numel(out)>=2, B = out{2}; end
if numel(out)>=3, A = out{3}; end

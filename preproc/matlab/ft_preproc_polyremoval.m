function [dat,beta,x] = ft_preproc_polyremoval(dat, order, varargin)

% FT_PREPROC_POLYREMOVAL removes an Nth order polynomial from the data
%
% Use as
%   [dat, beta, x] = ft_preproc_polyremoval(dat, order, ...)
% where
%   dat        data matrix (Nchans X Ntime)
%   order      the order of the polynomial
% 
% additional input arguments are provided as key-value pairs, or as a set of positional arguments (legacy style),
% in the following order: 
%   begsample, endsample, flag
% when using positional arguments, use [] to skip an optional argument 
%
%   begsample  index of the begin sample for the estimate of the polynomial (default = 1)
%   endsample  index of the end sample for the estimate of the polynomial (default = the last sample)
%   flag       optional boolean (default = true), see below
% and the output arguments are the data with the polynomial removed, the weights of
% the basis functions beta (Nchans X order+1) and the basis functions x (order+1 X
% Ntime).
%
% The basis functions are the powers 0 to order of a time axis. If the flag is true
% (the default), that time axis is standardised first, i.e. the mean is subtracted and
% it is divided by its standard deviation, which are computed over all samples of the
% data, not only the samples from begsample to endsample. This avoids numerical
% problems with the inversion of the covariance when the order of the polynomial or
% the number of samples is large; without it, a polynomial of a high order may not
% be removed properly. If the flag is false, the time axis is the sample index,
% starting at 0.
%
% The data with the polynomial removed is the same for both settings of the flag,
% except for numerical precision, but beta and x are not: with the flag the first
% basis function is a constant, and the weight for that is the fitted value in the
% center of the time axis, and the second basis function is the standardised time
% axis. Note that the default used to be false, and that it is now true.
%
% For example
%   ft_preproc_polyremoval(dat, 0)
% removes the mean value from each channel and
%   ft_preproc_polyremoval(dat, 1)
% removes the mean and the linear trend.
%
% If the data contains NaNs, these are ignored for the computation, but
% retained in the output.
%
% See also FT_PREPROC_BASELINECORRECT, FT_PREPROC_DETREND

% Copyright (C) 2008-2014, Robert Oostenveld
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
% $Id: ft_preproc_polyremoval.m$

% take the whole segment if begsample and endsample are not specified
if nargin<2 || isempty(order)
  ft_error('the order of the polynomial should be specified');
end
begsample = ft_getopt(varargin, 'begsample', 1);
endsample = ft_getopt(varargin, 'endsample', size(dat,2));
flag      = ft_getopt(varargin, 'flag',      true);

% This does not work on integer data
typ = class(dat);
if ~isa(dat, 'double') && ~isa(dat, 'single')
  dat = cast(dat, 'double');
end

usesamples = false(1,size(dat,2));
usesamples(begsample:endsample) = true;

% preprocessing fails on channels that contain NaN
if any(isnan(dat(:)))
  ft_warning('FieldTrip:dataContainsNaN', 'data contains NaN values');
  
  datnans = isnan(dat);
  
  % if a nan occurs, it's for all time points
  check1  = all(ismember(sum(datnans,1),[0 size(dat,1)]));
  
  % if a channel has nans, it's for all samples
  check2  = all(ismember(sum(datnans,2),[0 size(dat,2)])); 
  
  if ~(check1 || check2)
    usesamples = repmat(usesamples, [size(dat,1) 1]);
    usesamples = usesamples & ~isnan(dat);
  elseif check1
    usesamples(sum(datnans,1)==size(dat,1)) = false; % switch the nan samples off, they are not to be used for the regression
  end
else
  check1 = true;
  check2 = true;
end

% construct a "time" axis
nsamples = size(dat,2);
basis    = (1:nsamples)-1;
if flag
  % standardise the time axis, to avoid numerical problems with high orders
  basis = basis - mean(basis);
  sd    = std(basis);
  if sd>0
    % the standard deviation is zero for a single sample
    basis = basis./sd;
  end
end

% create a set of basis functions that will be fitted to the data
x = zeros(order+1,nsamples);
for i = 0:order
  x(i+1,:) = basis.^(i);
end

if ~(check1 || check2)
  % loop across rows
  beta    = zeros(size(dat,1),size(x,1));
  for k = 1:size(dat,1)
    invxcov   = inv(x(:,usesamples(k,:))*x(:,usesamples(k,:))');
    beta(k,:) = dat(k,usesamples(k,:))*x(:,usesamples(k,:))'*invxcov;
  end
else
  
  % estimate the contribution of the basis functions
  % beta = dat(:,begsample:endsample)/x(:,begsample:endsample); <-this leads to numerical issues, even in simple examples
  invxcov = pinv(x(:,usesamples)*x(:,usesamples)');
  beta    = dat(:,usesamples)*x(:,usesamples)'*invxcov;
end

% remove the estimated basis functions
dat = dat - beta*x;

% convert back to the original input type
dat = cast(dat, typ);

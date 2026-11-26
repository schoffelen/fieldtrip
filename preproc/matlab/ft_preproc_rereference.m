function [dat, ref] = ft_preproc_rereference(dat, varargin)

% FT_PREPROC_REREFERENCE computes the average reference over all EEG channels
% or rereferences the data to the selected channels
%
% Use as
%   [dat, ref] = ft_preproc_rereference(dat, ...)
% where
%   dat        data matrix (nchans X Ntime)
% 
% additional input arguments are provided as key-value pairs, or as a set of positional arguments (legacy style),
% in the following order: 
%   refchan, method, handlenan, leadfield
% when using positional arguments, use [] to skip an optional argument 
%
%   refchan    vector with indices of the new reference channels, or 'all' (default = 'all')
%   method     string, can be 'avg' (default), 'median', or 'rest'
%   handlenan  boolean, can be false (default) or true
%   leadfield  leadfield matrix (required for REST, otherwise empty)
%
% If the new reference channel(s) are not specified, the data will be
% rereferenced to the average of all channels.
%
% If the data that is used to compute the new reference contains NaNs,
% these will spread to all output channels, unless the handlenan flag has
% been set to true.
%
% For REST the leadfield should be a matrix (channels X sources)
% which is calculated by using the forward theory, based on
% the electrode montage, head model and equivalent source
% model.
%
% See also PREPROC

% Copyright (C) 1998-2021, Robert Oostenveld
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

refchan   = ft_getopt(varargin, 'refchan',   'all');
method    = ft_getopt(varargin, 'method',    'avg');
handlenan = ft_getopt(varargin, 'handlenan', false); % default is not to ignore nans
leadfield = ft_getopt(varargin, 'leadfield', []);

% determine the size of the data
nchans = size(dat, 1);

% determine the new reference channels
if isempty(refchan) || (ischar(refchan) && strcmp(refchan, 'all'))
  refchan = 1:nchans;
end

if isequal(method, 'rest') && isempty(leadfield)
  ft_error('Leadfield is required to re-refer to REST');
end

hasnan = any(any(isnan(dat(refchan,:))));

if hasnan && handlenan
  % preprocessing works differently if channels contain NaN
  switch method
    case 'avg'
      ref = nanmean(dat(refchan,:), 1);
    case 'median'
      ref = nanmedian(dat(refchan,:), 1);
    case 'rest'
      ft_error('handling of NaNs is not supported for the REST method');
    otherwise
      ft_error('unsupported method')
  end % switch
else
  % preprocessing fails on channels that contain NaN
  if any(isnan(dat(:)))
    ft_warning('FieldTrip:dataContainsNaN', 'data contains NaN values');
  end
  % compute the average value over the reference channels or re-referencing to REST
  switch method
    case 'avg'
      ref = mean(dat(refchan,:), 1);
    case 'median'
      ref = median(dat(refchan,:), 1);
    case 'rest' % re-referencing to REST
      dat = rest_refer(dat(refchan,:), leadfield(refchan,:)); % re-rerefencing to REST
    otherwise
      ft_error('unsupported method')
  end % switch
end

if ~isequal(method,'rest')
  % subtract the new reference from the data
  for chan=1:nchans
    dat(chan,:) = dat(chan,:) - ref;
  end
end

% -------------------------------------------------------------------------
% subfunction
function [data_z] = rest_refer(data,G)
%   Main function of Reference Electrode Standardization Technique
%   Input:
%         data:  The EEG potentials,channels X time points,
%                e.g. 62 channels X 10000 time points.
%         G: Lead Field matrix,channels X sources, e.g. 62 channels X 3000 sources.
%   Output:
%         data_z: The EEG potentials with zero reference,
%                channels X time points.
%
%  Edit by Li Dong (Oct. 26, 2017)
%   For more see http://www.neuro.uestc.edu.cn/rest/
%   Reference: 
%  Yao D (2001) A method to standardize a reference of scalp EEG recordings to a point at infinity.
%                       Physiol Meas 22:693?11. doi: 10.1088/0967-3334/22/4/305
%  Li Dong*, Fali Li, Qiang Liu, Xin Wen, Yongxiu Lai, Peng Xu and Dezhong Yao*. 
%              MATLAB Toolboxes for Reference Electrode Standardization Technique (REST) 
%              of Scalp EEG. Frontiers in Neuroscience,  2017:11(601).

if nargin < 2
  error('Please input the Lead Field matrix!');
end

nchans = size(data,1);
data = data - repmat(mean(data),nchans,1); % average

if size(data,1)~=size(G,1)
  error('No. of channels of leadfield matrix and data are NOT equal!');
end

Gar = G - repmat(mean(G),size(G,1),1);
data_z = G * pinv(Gar,0.05) * data;  % the value 0.05 is for real data;for
% simulated data, it may be set as zero.

data_z = data + repmat(mean(data_z),size(G,1),1); % V = V_avg + AVG(V_0)
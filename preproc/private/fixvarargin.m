function options = fixvarargin(list, outputflag, varargin)

% FIXVARARGIN converts a set of positional input arguments, specified by list, into
% a set of key-value pairs, or vice versa, depending on the outputflag.
%
% Use as
%   options = fixvarargin(list, outputflag, varargin{:})
% where
%   list       = cell-array with the names of the optional input arguments, in the
%                order in which they can be given as positional arguments
%   outputflag = 'keyvalue' to convert positional arguments to key-value pairs,
%                'positional' to convert key-value pairs to positional arguments
% and the remaining input arguments are either positional arguments or key-value pairs.
% The output is a cell-array with the converted arguments. Positional arguments that
% are not specified are returned as [].
%
% The input arguments are taken to be key-value pairs if their number is even, and
% every odd element is one of the names in list or 'backend'. Otherwise they are taken
% to be positional arguments. The key-value pair 'backend' can only be specified
% together with other key-value pairs, not following positional arguments.
%
% See also FT_GETOPT

if ~any(strcmp(outputflag, {'keyvalue', 'positional'}))
  error('FieldTrip:preproc:args', 'outputflag should be ''keyvalue'' or ''positional''');
end

% check whether the input arguments are key-value pairs, with known keys
keys     = varargin(1:2:end);
iskeyval = mod(numel(varargin), 2)==0 && all(cellfun(@ischar, keys)) && all(ismember(keys, [list(:)' {'backend'}]));

if iskeyval && strcmp(outputflag, 'keyvalue')
  options = varargin;
elseif iskeyval && strcmp(outputflag, 'positional')
  options = cell(1, numel(list));
  for i = 1:numel(list)
    idx = find(strcmp(list{i}, keys), 1);
    if ~isempty(idx)
      options{i} = varargin{2*idx};
    end
  end

elseif strcmp(outputflag, 'keyvalue')
  if any(cellfun(@(x) ischar(x) && strcmp(x, 'backend'), varargin))
    error('FieldTrip:preproc:args', 'the backend can only be specified with key-value pairs, not following positional arguments');
  elseif numel(varargin)>numel(list)
    error('FieldTrip:preproc:args', 'too many input arguments');
  end
  options = cell(1, 2*numel(list));
  options(1:2:end) = list;
  options(2:2:2*numel(varargin)) = varargin;

else
  % the input arguments are already positional
  options = varargin;
end

function value = get_option_with_default(opts, fieldname, default_value)
%GET_OPTION_WITH_DEFAULT Return an option value or a default value.
%
% value = signalalign.get_option_with_default(opts, fieldname, default_value)
% returns opts.(fieldname) when opts is a structure, the requested field
% exists and the field value is not empty. Otherwise, it returns
% default_value.
%
% Inputs:
%   opts          - Options structure to inspect.
%
%   fieldname     - Name of the option field to retrieve.
%
%   default_value - Value returned when the field is missing, empty or opts
%                   is not a structure.
%
% Output:
%   value         - Selected option value.
%
% Notes:
%   Empty option values are treated as unspecified and are replaced by the
%   provided default value.
%
% See also:
%   signalalign.defaultConfig

if isstruct(opts) && isfield(opts, fieldname) && ~isempty(opts.(fieldname))
    value = opts.(fieldname);
else
    value = default_value;
end

end
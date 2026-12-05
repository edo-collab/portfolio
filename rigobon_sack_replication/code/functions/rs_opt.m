function v = rs_opt(opts, name, default)
%RS_OPT  Return opts.(name) if present and non-empty, otherwise DEFAULT.
if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
    v = opts.(name);
else
    v = default;
end
end

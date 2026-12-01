function ch = channel_params(name)
%CHANNEL_PARAMS Shadowed-Rician parameters of the LEO satellite-HAPS link (Table I).
%   ch = channel_params('FHS')       frequent heavy shadowing (Abdi et al.)
%   ch = channel_params('Karasawa')  data set of Karasawa et al.
%
%   Fields: m (Nakagami parameter of the LOS component, integer), b (half of
%   the average scatter power, 2b = E|scatter|^2), omega (average LOS power),
%   name (label for plots).

switch lower(name)
    case {'fhs', 'heavy'}
        ch = struct('m', 1, 'b', 0.063,  'omega', 0.0007, 'name', 'Heavy shadowing');
    case 'karasawa'
        ch = struct('m', 2, 'b', 0.0158, 'omega', 0.1230, 'name', 'Karasawa');
    otherwise
        error('channel_params:unknown', 'Unknown channel ''%s''. Use ''FHS'' or ''Karasawa''.', name);
end
end

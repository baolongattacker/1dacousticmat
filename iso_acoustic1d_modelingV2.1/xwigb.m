function xwigb(seis, t, x, scale, LineWidth, mode, wiggle_fill, wigb_color, ax)
%% XWIGB - Plot 2D wiggle traces with optional fill and orientation
%
%   xwigb(seis, t, x, scale, LineWidth, mode, wiggle_fill, wigb_color, ax)
%
%   INPUTS:
%       seis        : 2D seismic matrix (nt x ntr)
%       t           : time/depth axis (nt x 1)
%       x           : trace positions (1 x ntr)
%       scale       : amplitude scaling factor (default: 0.75)
%       LineWidth   : wiggle trace line width (default: 1)
%       mode        : 'vertical' or 'horizontal' display (default: 'vertical')
%       wiggle_fill : 'no_fill' | 'peak_fill' | 'trough_fill' (default: 'no_fill')
%       wigb_color  : color for wiggle and fill (default: 'k')
%       ax          : axes handle (default: current axes)
%
%   Author: Zhang PingMin
%   Date: 2025-08-03
%   Copyright (c) 2025 WaveTomo. All rights reserved.

% Validate input dimensions
[nt, ntr] = size(seis);
if nt == 1 && ntr > 1
    seis = seis'; % transpose if single-row data
    [nt, ntr] = size(seis);
end

% Default time vector
if nargin < 2 || isempty(t)
    t = (1:nt)';
else
    t = t(:);
end

% Default trace positions
if nargin < 3 || isempty(x)
    x = 1:ntr;
else
    x = x(:)';
end

% Default parameters
if nargin < 4 || isempty(scale)
    scale = 0.75;
end
if nargin < 5 || isempty(LineWidth)
    LineWidth = 1;
end
if nargin < 6 || isempty(mode)
    mode = 'vertical';
end
if nargin < 7 || isempty(wiggle_fill)
    wiggle_fill = 'no_fill';
end
if nargin < 8 || isempty(wigb_color)
    wigb_color = 'k';
end
if nargin < 9 || isempty(ax)
    ax = gca;
end

% Time/space sampling intervals
dt = mean(diff(t));
if ntr == 1
    dtr = 1;
else
    dtr = mean(diff(x));
end
seis = scale * dtr * seis ./ max(abs(seis(:)));

% Normalize amplitude and apply scaling
seis = scale * dtr * seis ./ max(abs(seis(:)));
% Plot configuration
set(ax, 'NextPlot', 'add', 'Box', 'on');

for itr = 1:ntr
    xpos = x(itr);
    if strcmp(wiggle_fill, 'no_fill')
        % Simple wiggle trace
        time = t;
        trace = seis(:, itr) + xpos;
    else
        % Compute zero crossings for fill
        chg = find(seis(1:nt-1, itr).*seis(2:nt, itr) < 0);
        n_zero = length(chg) + 2;
        t_zero = [t(1) - dt; t(chg) - seis(chg, itr) .* ...
            (t(chg+1) - t(chg)) ./ (seis(chg+1, itr) - seis(chg, itr)); t(nt) + dt];
        s = sortrows([t, seis(:, itr); t_zero, zeros(n_zero, 1)]);

        trace = s(:, 2) + xpos;
        time = s(:, 1);
        % Fill logic
        trace_fill = trace;
        switch wiggle_fill
            case 'peak_fill'
                trace_fill(trace_fill < xpos) = xpos;
            case 'trough_fill'
                trace_fill(trace_fill > xpos) = xpos;
        end

        % Fill patch
        switch mode
            case 'horizontal'
                patch(ax, time, trace_fill, wigb_color, 'EdgeColor', 'w');
                line(ax, 'XData', [t(1), t(end)], 'YData', [xpos, xpos], 'Color', 'w');
            case 'vertical'
                patch(ax, trace_fill, time, wigb_color, 'EdgeColor', 'w');
                line(ax, 'XData', [xpos, xpos], 'YData', [t(1), t(end)], 'Color', 'w');
        end
    end

    % Plot wiggle trace
    switch mode
        case 'horizontal'
            line(ax, 'XData', time, 'YData', trace, 'LineWidth', LineWidth, 'Color', wigb_color);
        case 'vertical'
            line(ax, 'XData', trace, 'YData', time, 'LineWidth', LineWidth, 'Color', wigb_color);
    end
end

% Set axis limits and labels
switch mode
    case 'horizontal'
        set(ax, 'XLim', [t(1), t(end)], 'YLim', [x(1) - dtr, x(end) + dtr]);
        xlabel(ax, 'Time / ms');
        ylabel(ax, 'Trace Number');
    case 'vertical'
        set(ax, 'XLim', [x(1) - dtr, x(end) + dtr], 'YLim', [t(1), t(end)]);
        set(ax, 'YDir', 'reverse');
        xlabel(ax, 'Trace Number');
        ylabel(ax, 'Time / ms');
end

% Set display properties
set(ax, 'LineWidth', LineWidth+0.5);
set(ax, 'XAxisLocation', 'top');
set(ax, 'TickDir', 'out');
end

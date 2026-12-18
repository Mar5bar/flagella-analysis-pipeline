function [x, y, widths, numFrames] = loadRawCoordinates(filename, spatialScale)
%LOADRAWCOORDINATES Read traced coordinates written by the Fiji tracing script.
%
%   [x, y, widths, numFrames] = loadRawCoordinates(filename, spatialScale)
%
%   Each line of the file is one frame, holding space-separated "x,y,w"
%   triples in pixels, ordered along the traced skeleton. Returns cell
%   arrays (one cell per frame) of row vectors: x and y in micrometres and
%   widths (distance-map values) in pixels. Empty lines give empty frames.

    lines = readlines(filename);

    % Drop trailing empty lines (the file normally ends with a newline).
    lastNonEmpty = find(strlength(strtrim(lines)) > 0, 1, 'last');
    if isempty(lastNonEmpty)
        lastNonEmpty = 0;
    end
    lines = lines(1:lastNonEmpty);
    numFrames = numel(lines);

    x = cell(numFrames, 1);
    y = cell(numFrames, 1);
    widths = cell(numFrames, 1);

    for frame = 1 : numFrames
        values = sscanf(char(lines(frame)), '%f,%f,%f');
        numPoints = floor(numel(values) / 3);
        values = reshape(values(1:3*numPoints), 3, numPoints);
        x{frame} = values(1,:) * spatialScale;
        y{frame} = values(2,:) * spatialScale;
        widths{frame} = values(3,:);
    end
end

function frameFiles = GMP_export_nas_frames(initialNasFile, movingPathFile, outputDir)
%GMP_EXPORT_NAS_FRAMES Export a triangular NAS mesh at every trajectory pose.
% Click Run to use the defaults below, or call with three file/directory paths:
%   GMP_export_nas_frames('initial.nas', 'moving_path.txt', 'nas_frames')
% Trajectory: time_s x y z qw qx qy qz; NAS coordinates and positions in metres.
% Matches GeometryPose::apply in Code/MovingTarget.cpp:
%   point_frame = R(q_frame) * point_initial + position_frame - position_first.
% Rotation is about the NAS origin, NOT its centroid. Each quaternion is an
% absolute body-to-global attitude, including the quaternion of frame one.
% Input is a single CP=0 triangular mesh (GRID/GRID* + CTRIA3); no INCLUDE/CORD.
% Output uses free-field GRID with 17 significant digits, preserving IDs,
% connectivity, GRID CD/PS/SEID, and other original lines. No toolbox required.
% This exports mesh geometry only; loads and boundary conditions are not rotated.

scriptDir = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(initialNasFile)
    initialNasFile = fullfile(scriptDir, '..', 'x64', 'Release', '750MHz_10_cross_shift_y_minus20m.nas');
end
if nargin < 2 || isempty(movingPathFile)
    movingPathFile = fullfile(scriptDir, 'moving_path_helix_climb.txt');
end
[~, nasName] = fileparts(initialNasFile);
if nargin < 3 || isempty(outputDir)
    outputDir = fullfile(scriptDir, [nasName '_frames']);
end
initialNasFile = char(initialNasFile);
movingPathFile = char(movingPathFile);
outputDir = char(outputDir);

% Validate both inputs before creating any output.
[lines, gridLines, gridFields, gridComments, xyz] = readMesh(initialNasFile);
poses = readPoses(movingPathFile);
if isfile(outputDir)
    error('GMP:OutputExists', 'Output path is a file: %s', outputDir);
end
if isfolder(outputDir)
    contents = dir(outputDir);
    if any(~ismember({contents.name}, {'.', '..'}))
        error('GMP:OutputExists', ...
            'Output directory must be empty; choose a new directory: %s', outputDir);
    end
else
    [ok, message] = mkdir(outputDir);
    if ~ok
        error('GMP:WriteFailed', 'Cannot create %s: %s', outputDir, message);
    end
end

frameCount = size(poses, 1);
frameFiles = cell(frameCount, 1);
indexLines = cell(frameCount + 1, 1);
indexLines{1} = sprintf('frame\ttime_s\tnas_file');
for frame = 1:frameCount
    q = poses(frame, 5:8);
    w = q(1); x = q(2); y = q(3); z = q(4);
    R = [1-2*(y*y+z*z), 2*(x*y-z*w),   2*(x*z+y*w); ...
         2*(x*y+z*w),   1-2*(x*x+z*z), 2*(y*z-x*w); ...
         2*(x*z-y*w),   2*(y*z+x*w),   1-2*(x*x+y*y)];
    translation = poses(frame, 2:4) - poses(1, 2:4);
    % Always start from the original mesh; never accumulate frame transforms.
    transformed = xyz * R.' + translation;
    if any(~isfinite(transformed(:)))
        error('GMP:InvalidGeometry', 'Non-finite coordinates at frame %d.', frame);
    end
    outputLines = lines;
    for node = 1:size(xyz, 1)
        outputLines{gridLines(node)} = sprintf( ...
            'GRID,%s,0,%.17g,%.17g,%.17g,%s,%s,%s%s', ...
            gridFields{node, 1}, transformed(node, 1), transformed(node, 2), ...
            transformed(node, 3), gridFields{node, 2:4}, gridComments{node});
    end
    name = sprintf('%s_frame_%06d.nas', nasName, frame);
    frameFiles{frame} = fullfile(outputDir, name);
    header = sprintf(['$ Generated frame %d; time_s=%.17g\n' ...
        '$ Transform: R(q)*point_initial + position - position_first\n'], ...
        frame, poses(frame, 1));
    writeBytes(frameFiles{frame}, [header strjoin(outputLines, newline)]);
    indexLines{frame + 1} = sprintf('%d\t%.17g\t%s', frame, poses(frame, 1), name);
end
writeBytes(fullfile(outputDir, 'frame_index.txt'), ...
    unicode2native([strjoin(indexLines, newline) newline], 'UTF-8'));
fprintf('Wrote %d NAS frames to %s\n', frameCount, outputDir);
fprintf('Frame/time mapping: %s\n', fullfile(outputDir, 'frame_index.txt'));
end

function [lines, gridLines, gridFields, comments, xyz] = readMesh(filename)
lines = readLines(filename);
gridLines = zeros(0, 1);
gridFields = cell(0, 4);
comments = cell(0, 1);
xyz = zeros(0, 3);
nodeIds = zeros(0, 1);
faceIds = zeros(0, 1);
faceNodes = zeros(0, 3);
line = 1;
while line <= numel(lines)
    [text, comment] = withoutComment(lines{line}, '$');
    if isempty(strtrim(text))
        line = line + 1;
        continue;
    end
    free = contains(text, ',');
    if free
        fields = strtrim(strsplit(text, ',', 'CollapseDelimiters', false));
        card = fields{1};
    else
        card = field(text, 1, 8);
        width = 8;
        if strcmp(card, 'GRID*'), width = 16; end
        count = 9;
        if width == 16, count = 5; end
        fields = cell(1, count);
        fields{1} = card;
        for k = 2:count
            fields{k} = field(text, 9 + (k-2)*width, width);
        end
    end
    if strcmp(card, 'GRID') || strcmp(card, 'GRID*')
        startLine = line;
        if free && strcmp(card, 'GRID*')
            error('GMP:InvalidMesh', 'Free-field GRID* is unsupported at line %d.', line);
        end
        if numel(fields) < 9, fields(end+1:9) = {''}; end
        id = integer(fields{2}, false, line);
        if ~isempty(fields{3}) && integer(fields{3}, true, line) ~= 0
            error('GMP:InvalidMesh', 'GRID CP must be empty or 0 at line %d.', line);
        end
        point = [number(fields{4}, line), number(fields{5}, line), 0];
        if strcmp(card, 'GRID*')
            label = strtrim(regexprep(field(text, 73, 8), '^\*', ''));
            line = line + 1;
            while line <= numel(lines)
                [continuation, continuationComment] = withoutComment(lines{line}, '$');
                if ~isempty(strtrim(continuation)), break; end
                line = line + 1;
            end
            if line > numel(lines) || continuation(1) ~= '*'
                error('GMP:InvalidMesh', 'Missing GRID* continuation after line %d.', startLine);
            end
            actualLabel = strtrim(regexprep(field(continuation, 1, 8), '^\*', ''));
            if ~isempty(label) && ~strcmp(label, actualLabel)
                error('GMP:InvalidMesh', 'GRID* continuation label mismatch at line %d.', line);
            end
            if ~isempty(field(continuation, 73, 8))
                error('GMP:InvalidMesh', 'Extra GRID* continuation at line %d.', line);
            end
            point(3) = number(field(continuation, 9, 16), line);
            for k = 1:3
                fields{6+k} = field(continuation, 9 + k*16, 16);
            end
            % Remove only the consumed continuation, retaining its comment.
            lines{line} = continuationComment;
        else
            point(3) = number(fields{6}, line);
            if (free && numel(fields) > 9 && any(~cellfun('isempty', fields(10:end)))) || ...
                    (~free && ~isempty(field(text, 73, 8)))
                error('GMP:InvalidMesh', 'GRID continuation unsupported at line %d.', line);
            end
        end
        gridLines(end+1, 1) = startLine; %#ok<AGROW>
        gridFields(end+1, :) = [{sprintf('%d', id)}, fields(7:9)]; %#ok<AGROW>
        comments{end+1, 1} = comment; %#ok<AGROW>
        xyz(end+1, :) = point; %#ok<AGROW>
        nodeIds(end+1, 1) = id; %#ok<AGROW>
    elseif strcmp(card, 'CTRIA3')
        if numel(fields) < 6, fields(end+1:6) = {''}; end
        if ~isempty(fields{3}), integer(fields{3}, false, line); end
        faceIds(end+1, 1) = integer(fields{2}, false, line); %#ok<AGROW>
        faceNodes(end+1, :) = [integer(fields{4}, false, line), ...
            integer(fields{5}, false, line), integer(fields{6}, false, line)]; %#ok<AGROW>
    elseif strcmp(card, 'INCLUDE') || strcmp(card, 'GRDSET') || ...
            startsWith(card, 'CORD') || startsWith(card, 'CQUAD') || ...
            startsWith(card, 'CTRIA') || ...
            any(strcmp(card, {'CTETRA', 'CHEXA', 'CPENTA'}))
        error('GMP:InvalidMesh', 'Unsupported mesh card %s at line %d.', card, line);
    end
    line = line + 1;
end
if isempty(xyz) || isempty(faceNodes)
    error('GMP:InvalidMesh', 'NAS must contain GRID nodes and CTRIA3 triangles.');
end
if numel(unique(nodeIds)) ~= numel(nodeIds) || numel(unique(faceIds)) ~= numel(faceIds)
    error('GMP:InvalidMesh', 'Duplicate GRID or CTRIA3 IDs.');
end
[found, nodeIndices] = ismember(faceNodes, nodeIds);
if any(~found(:)) || any(any(diff(sort(faceNodes, 2), 1, 2) == 0))
    error('GMP:InvalidMesh', 'CTRIA3 references a missing or repeated node.');
end
ab = xyz(nodeIndices(:, 2), :) - xyz(nodeIndices(:, 1), :);
ac = xyz(nodeIndices(:, 3), :) - xyz(nodeIndices(:, 1), :);
normal = cross(ab, ac, 2);
twiceArea = hypot(hypot(normal(:, 1), normal(:, 2)), normal(:, 3));
if any(~isfinite(twiceArea) | twiceArea <= 0)
    error('GMP:InvalidMesh', 'CTRIA3 contains a degenerate or non-finite triangle.');
end
end

function poses = readPoses(filename)
lines = readLines(filename);
poses = zeros(0, 8);
for line = 1:numel(lines)
    text = strtrim(withoutComment(lines{line}, '#'));
    if isempty(text), continue; end
    fields = regexp(text, '\s+', 'split');
    if numel(fields) ~= 8
        error('GMP:InvalidPath', 'Expected time x y z qw qx qy qz at line %d.', line);
    end
    row = cellfun(@(value) number(value, line), fields);
    q = row(5:8);
    scale = max(abs(q));
    if scale == 0
        error('GMP:InvalidPath', 'Zero quaternion at line %d.', line);
    end
    q = q / scale;
    row(5:8) = q / norm(q);
    poses(end+1, :) = row; %#ok<AGROW>
end
if isempty(poses) || any(diff(poses(:, 1)) <= 0)
    error('GMP:InvalidPath', 'Trajectory must be nonempty with strictly increasing time.');
end
end

function value = integer(text, allowZero, line)
if isempty(regexp(text, '^\+?[0-9]+$', 'once'))
    error('GMP:InvalidMesh', 'Invalid integer at line %d: %s', line, text);
end
value = str2double(text);
if ~isfinite(value) || value < ~allowZero || value > double(intmax('int32'))
    error('GMP:InvalidMesh', 'Integer out of range at line %d: %s', line, text);
end
end

function value = number(text, line)
normalized = regexprep(text, '[Dd]', 'E');
if ~contains(lower(normalized), 'e')
    normalized = regexprep(normalized, '(?<=[0-9.])([+-][0-9]+)$', 'E$1');
end
if isempty(regexp(normalized, '^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?$', 'once'))
    error('GMP:InvalidNumber', 'Invalid number at line %d: %s', line, text);
end
value = str2double(normalized);
if ~isfinite(value)
    error('GMP:InvalidNumber', 'Non-finite number at line %d.', line);
end
end

function value = field(text, first, width)
value = '';
if first <= numel(text)
    value = strtrim(text(first:min(first+width-1, numel(text))));
end
end

function [text, comment] = withoutComment(text, marker)
comment = '';
at = strfind(text, marker);
if ~isempty(at)
    comment = text(at(1):end);
    text = text(1:at(1)-1);
end
end

function lines = readLines(filename)
[fid, message] = fopen(filename, 'rb');
if fid < 0
    error('GMP:ReadFailed', 'Cannot open %s: %s', filename, message);
end
try
    bytes = fread(fid, Inf, '*uint8');
    [message, code] = ferror(fid);
    % fread(..., Inf) reports EOF through ferror even after a successful read.
    if code ~= 0 && ~feof(fid)
        error('GMP:ReadFailed', 'Cannot read %s: %s', filename, message);
    end
    closeStatus = fclose(fid);
    fid = -1;
    if closeStatus ~= 0, error('GMP:ReadFailed', 'Cannot close %s.', filename); end
catch cause
    if fid >= 0, fclose(fid); end
    rethrow(cause);
end
% Byte mapping preserves the encoding of original comments and other cards.
lines = regexp(char(bytes.'), '\r\n|\n|\r', 'split').';
end

function writeBytes(filename, text)
[fid, message] = fopen(filename, 'wb');
if fid < 0
    error('GMP:WriteFailed', 'Cannot create %s: %s', filename, message);
end
try
    count = fwrite(fid, uint8(text), 'uint8');
    [message, code] = ferror(fid);
    if code ~= 0 || count ~= numel(text)
        error('GMP:WriteFailed', 'Cannot write %s: %s', filename, message);
    end
    closeStatus = fclose(fid);
    fid = -1;
    if closeStatus ~= 0, error('GMP:WriteFailed', 'Cannot close %s.', filename); end
catch cause
    if fid >= 0, fclose(fid); end
    if isfile(filename), delete(filename); end
    rethrow(cause);
end
end

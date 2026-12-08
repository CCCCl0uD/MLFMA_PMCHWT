function test_GMP_export_nas_frames
% Synthetic mesh checks only; no electromagnetic solver or production mesh.
root = fileparts(fileparts(mfilename('fullpath')));
oldPath = path;
cleanup = onCleanup(@() path(oldPath));
addpath(fullfile(root, 'GMP_Moving'));
parent = fullfile(root, 'output', 'nas_frames_validation');
if ~isfolder(parent), mkdir(parent); end
work = tempname(parent);
mkdir(work);

% One mesh covers free, small and large GRID records. The large continuation
% uses the exact CADFEKO-style '*      1' label and intervening comments.
small = sprintf('%-8s%8s%8s%8s%8s%8s', ...
    'GRID', '202', '', '0', '.1+1', '0');
large = sprintf('%-8s%16s%16s%16s%16s%8s\n', ...
    'GRID*', '303', '', '0', '0', '1');
large = [large sprintf('$ between halves\n\n') ...
    sprintf('%-8s%16s%16s%16s%16s $ continuation\n', ...
    '*      1', '1.0D+0', '0', '123', '0')];
mesh = [sprintf('$ unchanged bytes: %c%c\nBEGIN BULK\n', 163, 255) ...
    sprintf('GRID,101,,1D0,0,0,0,123,0 $ free comment\n') ...
    small newline large ...
    sprintf('CTRIA3,7,44,101,202,303\nENDDATA\n')];
nas = fullfile(work, 'mixed.nas');
trajectory = fullfile(work, 'path.txt');
put(nas, mesh);
poses = sprintf(['# time x y z qw qx qy qz\n' ...
    '0 10 20 30 2 0 0 2\n' ...
    '0.5 12 23 34 1 0 0 0\n' ...
    '1 15 20 32 1 0 1 0\n']);
put(trajectory, poses);
out = fullfile(work, 'frames');
files = GMP_export_nas_frames(nas, trajectory, out);
assert(numel(files) == 3);
expected = {[0 1 0; -1 0 0; 0 0 1], ...
    [3 3 4; 2 4 4; 2 3 5], [5 0 1; 5 1 2; 6 0 2]};
for k = 1:3
    assert(isfile(files{k}));
    text = get(files{k});
    assert(contains(text, sprintf('$ unchanged bytes: %c%c', 163, 255)));
    assert(contains(text, 'CTRIA3,7,44,101,202,303'));
    assert(contains(text, '$ free comment') && contains(text, '$ between halves'));
    assert(contains(text, '$ continuation') && contains(text, 'ENDDATA'));
    [ids, points, tails] = outputNodes(text);
    assert(isequal(ids, [101; 202; 303]));
    delta = points - expected{k};
    assert(max(abs(delta(:))) < 1e-12, 'Frame %d transform is incorrect.', k);
    assert(strcmp(tails{1}, '0,123,0') && strcmp(tails{3}, '0,123,0'));
    assert(~contains(text, 'GRID*'));
end
assert(strcmp(get(nas), mesh), 'Source NAS was modified.');
assert(strcmp(get(trajectory), poses), 'Source trajectory was modified.');
index = get(fullfile(out, 'frame_index.txt'));
assert(contains(index, sprintf('2\t0.5\tmixed_frame_000002.nas')));

% Index names are UTF-8, while original NAS comments remain byte-preserved.
unicodeName = char([20013 25991]);
unicodeNas = fullfile(work, [unicodeName '.nas']);
put(unicodeNas, mesh);
unicodeOut = fullfile(work, 'unicode_frames');
GMP_export_nas_frames(unicodeNas, trajectory, unicodeOut);
unicodeIndex = native2unicode(uint8(get(fullfile(unicodeOut, 'frame_index.txt'))), 'UTF-8');
assert(contains(unicodeIndex, [unicodeName '_frame_000001.nas']));

before = get(files{1});
expectFailure(@() GMP_export_nas_frames(nas, trajectory, out), 'GMP:OutputExists');
assert(strcmp(get(files{1}), before), 'Existing output was overwritten.');

badMeshes = {strrep(mesh, 'GRID,101,,', 'GRID,101,1,'), ...
    strrep(mesh, 'CTRIA3,7,44,101,202,303', 'CTRIA3,7,44,101,202,999'), ...
    [mesh sprintf('GRID,101,,0,0,0\n')], ...
    [mesh sprintf('INCLUDE other.nas\n')], ...
    strrep(mesh, '*      1', '*      2'), ...
    strrep(mesh, 'CTRIA3,7,44,', 'CTRIA3,7,0,'), ...
    strrep(mesh, 'GRID,101,,1D0,0,0,', 'GRID,101,,0,0,1,')};
for k = 1:numel(badMeshes)
    bad = fullfile(work, sprintf('bad_mesh_%d.nas', k));
    put(bad, badMeshes{k});
    destination = fullfile(work, sprintf('bad_mesh_output_%d', k));
    expectFailure(@() GMP_export_nas_frames(bad, trajectory, destination), 'GMP:InvalidMesh');
    assert(~isfolder(destination), 'Invalid input created output.');
end
badPaths = {sprintf('0 0 0 0 0 0 0 0\n'), ...
    sprintf('0 0 0 0 1 0 0 0\n0 1 0 0 1 0 0 0\n'), ...
    sprintf('1 0 0 0 1 0 0 0\n0 1 0 0 1 0 0 0\n'), ...
    sprintf('0 0 0 0 1 0 0\n')};
for k = 1:numel(badPaths)
    bad = fullfile(work, sprintf('bad_path_%d.txt', k));
    put(bad, badPaths{k});
    destination = fullfile(work, sprintf('bad_path_output_%d', k));
    expectFailure(@() GMP_export_nas_frames(nas, bad, destination), 'GMP:InvalidPath');
    assert(~isfolder(destination), 'Invalid input created output.');
end
fprintf('GMP_export_nas_frames: synthetic checks passed. Fixtures: %s\n', work);
end

function [ids, points, tails] = outputNodes(text)
lines = regexp(text, '\r\n|\n|\r', 'split');
lines = lines(startsWith(lines, 'GRID,'));
ids = zeros(numel(lines), 1);
points = zeros(numel(lines), 3);
tails = cell(numel(lines), 1);
for k = 1:numel(lines)
    body = regexp(lines{k}, '^[^$]*', 'match', 'once');
    fields = strtrim(strsplit(body, ',', 'CollapseDelimiters', false));
    ids(k) = str2double(fields{2});
    assert(strcmp(fields{3}, '0'));
    points(k, :) = cellfun(@str2double, fields(4:6));
    tails{k} = strjoin(fields(7:9), ',');
end
end

function expectFailure(action, expectedId)
try
    action();
catch cause
    assert(strcmp(cause.identifier, expectedId), ...
        'Expected %s, got %s: %s', expectedId, cause.identifier, cause.message);
    return;
end
error('Test:MissingFailure', 'Expected %s.', expectedId);
end

function put(filename, text)
fid = fopen(filename, 'wb');
assert(fid >= 0, 'Cannot create fixture: %s', filename);
count = fwrite(fid, uint8(text), 'uint8');
status = fclose(fid);
assert(count == numel(text) && status == 0, 'Fixture write failed: %s', filename);
end

function text = get(filename)
fid = fopen(filename, 'rb');
assert(fid >= 0, 'Cannot read fixture: %s', filename);
bytes = fread(fid, Inf, '*uint8');
status = fclose(fid);
assert(status == 0);
text = char(bytes.');
end

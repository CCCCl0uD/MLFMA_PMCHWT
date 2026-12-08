% Generate a uniform straight-climb trajectory for the Moving modes.
% Output: time_s x y z qw qx qy qz (seconds, metres, scalar-first quaternion).
% Global +Z is upward; body +X is the nose and body +Z is the up axis.
% Body -> global attitude follows velocity with zero roll.

clear; clc;

outFile = fullfile(fileparts(mfilename('fullpath')), 'moving_path_climb.txt');

% ---- User parameters ----
dt = 0.5;                     % s, uniform slow-time interval
timeLength = 10.0;             % s, must be an integer multiple of dt
targetOriginGlobal0 = [0 0 0]; % m, initial rigid-body reference origin
horizontalSpeed = 5.0;         % m/s; set to 0 for vertical climb
climbRate = 2.0;               % m/s, positive upward
headingDeg = 0.0;              % horizontal heading: 0 = +X, 90 = +Y

% Attitude is computed from heading and the climb angle implied by velocity.
% The input mesh must use +X as its nose; it is pitched/yawed from frame one.
validateattributes(dt, {'double'}, {'real', 'finite', 'scalar', 'positive'});
validateattributes(timeLength, {'double'}, {'real', 'finite', 'scalar', 'positive'});
validateattributes(targetOriginGlobal0, {'double'}, {'real', 'finite', 'size', [1 3]});
validateattributes(horizontalSpeed, {'double'}, {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(climbRate, {'double'}, {'real', 'finite', 'scalar', 'positive'});
validateattributes(headingDeg, {'double'}, {'real', 'finite', 'scalar'});

stepRatio = timeLength / dt;
stepCount = round(stepRatio);
if ~isfinite(stepRatio) || stepCount < 1 || stepCount >= flintmax || ...
        abs(stepRatio - stepCount) > 64 * eps(max(1, stepRatio))
    error('timeLength must be an integer multiple of dt, with at least one interval.');
end

% ---- Generate poses ----
% Do not append a shorter final step: the Doppler script needs uniform time.
t = (0:stepCount).' * dt;
headingDeg = mod(headingDeg, 360);
velocityGlobal = [horizontalSpeed * cosd(headingDeg), ...
                  horizontalSpeed * sind(headingDeg), climbRate];
pos = targetOriginGlobal0 + t * velocityGlobal;

% R = Rz(heading) * Ry(-climbAngle): negative Y rotation raises body +X.
% In a vertical climb, heading only sets the lateral orientation.
climbAngleDeg = atan2d(climbRate, horizontalSpeed);
ch = cosd(headingDeg / 2); sh = sind(headingDeg / 2);
cg = cosd(climbAngleDeg / 2); sg = sind(climbAngleDeg / 2);
attitudeQuat0 = [ch * cg, sh * sg, -ch * sg, sh * cg];
attitudeQuat0 = attitudeQuat0 ./ norm(attitudeQuat0);
q = repmat(attitudeQuat0, numel(t), 1);
data = [t pos q];

% Small self-check before opening the output file.
timeSteps = diff(t);
actualDt = median(timeSteps);
assert(size(data, 2) == 8 && all(isfinite(data(:))), ...
    'Generated poses must have eight finite columns.');
assert(all(timeSteps > 0) && max(abs(timeSteps - actualDt)) <= 1e-6 * actualDt, ...
    'Generated times must be strictly increasing and uniformly sampled.');
assert(all(diff(pos(:, 3)) > 0), ...
    'Altitude increments are not resolvable; adjust the origin, climb rate or time step.');
assert(all(abs(sum(q.^2, 2) - 1) < 1e-12), ...
    'Generated quaternions must have unit length.');
% First rotation-matrix column, using the C++ quaternion convention.
noseGlobal = [1 - 2 * (q(1, 3)^2 + q(1, 4)^2), ...
              2 * (q(1, 2) * q(1, 3) + q(1, 1) * q(1, 4)), ...
              2 * (q(1, 2) * q(1, 4) - q(1, 1) * q(1, 3))];
velocityUnit = velocityGlobal ./ max(abs(velocityGlobal));
velocityUnit = velocityUnit ./ norm(velocityUnit);
assert(norm(noseGlobal - velocityUnit) < 1e-12, ...
    'Body +X must point along the climb velocity.');

writeClimbPath(outFile, data, velocityGlobal, headingDeg, climbAngleDeg, dt);
fprintf('Wrote %d states to %s\n', size(data, 1), outFile);
fprintf('Velocity = (%.12g, %.12g, %.12g) m/s; climb angle = %.12g deg.\n', ...
    velocityGlobal(1), velocityGlobal(2), velocityGlobal(3), ...
    climbAngleDeg);
fprintf('Start = (%.12g, %.12g, %.12g) m; end = (%.12g, %.12g, %.12g) m.\n', ...
    pos(1, 1), pos(1, 2), pos(1, 3), pos(end, 1), pos(end, 2), pos(end, 3));

function writeClimbPath(outFile, data, velocityGlobal, headingDeg, climbAngleDeg, dt)
[fid, message] = fopen(outFile, 'w');
if fid < 0
    error('Cannot open %s for writing: %s', outFile, message);
end
try
    fprintf(fid, '# time_s x y z qw qx qy qz\n');
    fprintf(fid, '# Uniform straight climb; global +Z upward; heading = %.12g deg; climb angle = %.12g deg.\n', ...
        headingDeg, climbAngleDeg);
    fprintf(fid, '# Velocity = (%.12g, %.12g, %.12g) m/s; dt = %.12g s; duration = %.12g s.\n', ...
        velocityGlobal(1), velocityGlobal(2), velocityGlobal(3), dt, data(end, 1));
    fprintf(fid, '# Quaternion is body -> global; body +X follows velocity, zero roll.\n');
    fprintf(fid, '%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n', data.');
    [message, errorNumber] = ferror(fid);
    if errorNumber ~= 0
        error('Failed to write %s: %s', outFile, message);
    end
    closeStatus = fclose(fid);
    fid = -1;
    if closeStatus ~= 0
        error('Failed to close output file: %s', outFile);
    end
catch cause
    if fid >= 0
        try
            fclose(fid);
        catch
            % Preserve the original write failure.
        end
    end
    rethrow(cause);
end
end

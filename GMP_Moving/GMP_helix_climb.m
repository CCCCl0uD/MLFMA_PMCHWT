% 生成绕全局 +Z 方向按右手规则盘旋、同时沿 +Z 匀速上升的轨迹。
% 输出：time_s x y z qw qx qy qz，单位为 s、m，四元数标量在前。
% 与 GMP_climb.m 一致：四元数为绝对 body -> global 姿态；机头为机体 +X。
% 机头保持水平并沿盘旋的水平切线转向；机翼绕机体 +X（机头轴）侧倾。
% 沿 +Z 上升仅改变目标位置，不额外抬高机头。
% 不需要额外工具箱。

clear; clc;

outFile = fullfile(fileparts(mfilename('fullpath')), 'moving_path_helix_climb.txt');

% ---- 用户参数 ----
dt = 0.5;                       % s，均匀慢时间采样间隔
timeLength = 10.0;               % s，必须为 dt 的整数倍
orbitCenterGlobal = [0 0 0];     % m，轴线穿过此点并平行全局 +Z；Z 值为初始高度
orbitRadius = 20.0;              % m，水平盘旋半径，必须大于零
turnPeriod = 5.0;               % s，每圈所需时间，正值固定为绕 +Z 的右手方向
climbRate = 2.0;                 % m/s，沿全局 +Z 的上升速度，必须大于零
initialAzimuthDeg = -90.0;       % 起点方位：-90 = 圆心的 -Y 侧，0 = +X 侧，90 = +Y 侧
rollDeg = -20.0;                % deg，机翼侧倾角：绕机体自身 +X 滚转，负角向圆心内倾

% 默认：起点 (0,-10,0)，10 s 完成一圈，上升到 (0,-10,20)，向内倾斜 20 度。
% 从 +Z 端朝原点看，盘旋方向为逆时针；初始机头水平投影沿 +X。
% rollDeg=0 机翼不侧倾，正角向外侧倾；机头始终保持水平。
% 机翼需沿机体 +/-Y 展开，输入网格以 +X 为机头、+Z 为上方。
validateattributes(dt, {'double'}, {'real','finite','scalar','positive'});
validateattributes(timeLength, {'double'}, {'real','finite','scalar','positive'});
validateattributes(orbitCenterGlobal, {'double'}, {'real','finite','size',[1 3]});
validateattributes(orbitRadius, {'double'}, {'real','finite','scalar','positive'});
validateattributes(turnPeriod, {'double'}, {'real','finite','scalar','positive'});
validateattributes(climbRate, {'double'}, {'real','finite','scalar','positive'});
validateattributes(initialAzimuthDeg, {'double'}, {'real','finite','scalar'});
validateattributes(rollDeg, {'double'}, {'real','finite','scalar'});

stepRatio = timeLength / dt;
stepCount = round(stepRatio);
if ~isfinite(stepRatio) || stepCount < 1 || stepCount >= flintmax || ...
        abs(stepRatio-stepCount) > 64*eps(max(1,stepRatio))
    error('timeLength must be an integer multiple of dt, with at least one interval.');
end
omega = 2*pi / turnPeriod;
horizontalSpeed = orbitRadius * omega;
assert(isfinite(omega) && omega>0 && isfinite(horizontalSpeed) && horizontalSpeed>0, ...
    'The radius and turn period must produce a finite positive orbital speed.');
assert(omega*dt < pi, ...
    'dt must be smaller than turnPeriod/2 to resolve the right-handed turn between frames.');

% ---- 螺旋轨迹：方位角随时间增大，高度随时间增大 ----
t = (0:stepCount).' * dt;
theta0 = deg2rad(mod(initialAzimuthDeg+180,360)-180);
theta = theta0 + omega*t;
pos = orbitCenterGlobal + ...
    [orbitRadius*cos(theta), orbitRadius*sin(theta), climbRate*t];
velocityGlobal = [-horizontalSpeed*sin(theta), horizontalSpeed*cos(theta), ...
                  repmat(climbRate,numel(t),1)];

% ---- 姿态：R = Rz(heading) * Rx(roll)，机头水平转向，机翼侧倾 ----
% heading 不逐帧取模，也不强制 qw>=0，避免跨越一圈时人为翻转四元数符号。
heading = theta + pi/2;
pathClimbAngle = atan2(climbRate,horizontalSpeed); % 轨迹爬升角，不用于机头俯仰
ch = cos(heading/2); sh = sin(heading/2);
% 右乘机体系滚转四元数；左乘会变成绕固定全局 +X 转动并改变机头朝向。
cr = cosd(rollDeg/2); sr = sind(rollDeg/2);
q = [ch*cr, ch*sr, sh*sr, sh*cr];
q = q ./ sqrt(sum(q.^2,2));
data = [t pos q];

% 沿用爬升脚本的输出前保护，防止无效坐标或不匹配姿态写入路径文件。
timeSteps = diff(t);
actualDt = median(timeSteps);
assert(size(data,2)==8 && all(isfinite(data(:))), ...
    'Generated poses must have eight finite columns.');
assert(all(timeSteps>0) && max(abs(timeSteps-actualDt))<=1e-6*actualDt, ...
    'Generated times must be strictly increasing and uniformly sampled.');
assert(all(diff(pos(:,3))>0), ...
    'Altitude increments are not resolvable; adjust the center, climb rate or time step.');
assert(all(abs(sum(q.^2,2)-1)<1e-12), 'Generated quaternions must have unit length.');
assert(all(sum(q(1:end-1,:).*q(2:end,:),2)>0), ...
    'Quaternion samples must follow a continuous, resolved turn.');
noseGlobal = [1-2*(q(:,3).^2+q(:,4).^2), ...
    2*(q(:,2).*q(:,3)+q(:,1).*q(:,4)), ...
    2*(q(:,2).*q(:,4)-q(:,1).*q(:,3))];
horizontalDirection = [velocityGlobal(:,1:2)/horizontalSpeed,zeros(numel(t),1)];
assert(max(sqrt(sum((noseGlobal-horizontalDirection).^2,2)))<1e-12, ...
    'The nose must remain horizontal and follow the horizontal motion direction.');
% 机体上方向在水平左侧（圆心方向）的分量应为 -sin(rollDeg)。
leftGlobal = [-sin(heading),cos(heading),zeros(numel(t),1)];
upGlobal = [2*(q(:,2).*q(:,4)+q(:,1).*q(:,3)), ...
    2*(q(:,3).*q(:,4)-q(:,1).*q(:,2)), ...
    1-2*(q(:,2).^2+q(:,3).^2)];
assert(max(abs(sum(upGlobal.*leftGlobal,2)+sind(rollDeg)))<1e-12, ...
    'Body-axis roll must preserve the requested tilt direction and angle.');

writeHelixPath(outFile,data,orbitCenterGlobal,orbitRadius,turnPeriod,climbRate,dt,rollDeg);
fprintf('Wrote %d states to %s\n',size(data,1),outFile);
fprintf('Right-handed +Z helix: radius = %.12g m; period = %.12g s; turns = %.12g.\n', ...
    orbitRadius,turnPeriod,timeLength/turnPeriod);
fprintf('Horizontal speed = %.12g m/s; climb rate = %.12g m/s; trajectory climb angle = %.12g deg.\n', ...
    horizontalSpeed,climbRate,rad2deg(pathClimbAngle));
fprintf('Nose pitch = 0 deg; wing bank = %.12g deg (negative inward, positive outward).\n',rollDeg);
fprintf('Start = (%.12g, %.12g, %.12g) m; end = (%.12g, %.12g, %.12g) m.\n', ...
    pos(1,1),pos(1,2),pos(1,3),pos(end,1),pos(end,2),pos(end,3));

function writeHelixPath(outFile,data,center,radius,period,climbRate,dt,rollDeg)
[fid,message] = fopen(outFile,'w');
if fid<0
    error('Cannot open %s for writing: %s',outFile,message);
end
try
    fprintf(fid,'# time_s x y z qw qx qy qz\n');
    fprintf(fid,'# Right-handed helix about +Z: increasing azimuth, counterclockwise viewed from +Z toward the origin.\n');
    fprintf(fid,'# Axis through (%.12g, %.12g); initial altitude = %.12g m; radius = %.12g m; period = %.12g s.\n', ...
        center(1),center(2),center(3),radius,period);
    fprintf(fid,'# Climb rate = %.12g m/s; dt = %.12g s; duration = %.12g s.\n', ...
        climbRate,dt,data(end,1));
    fprintf(fid,'# Quaternion is absolute body -> global; nose follows horizontal velocity with zero pitch; wing bank = %.12g deg.\n',rollDeg);
    fprintf(fid,'%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n',data.');
    [message,errorNumber] = ferror(fid);
    if errorNumber~=0
        error('Failed to write %s: %s',outFile,message);
    end
    closeStatus = fclose(fid);
    fid = -1;
    if closeStatus~=0
        error('Failed to close output file: %s',outFile);
    end
catch cause
    if fid>=0
        try
            fclose(fid);
        catch
            % 保留原始写入错误。
        end
    end
    rethrow(cause);
end
end

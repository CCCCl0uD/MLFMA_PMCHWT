% 同时对实测列 2、4 和仿真列 3、5 进行固定 5 度平滑。
% 第一列须为严格递增的角度（单位：度），输出时保持不变。
% 沿用后向滑动平均：按当前角度及之前 5 度范围内的数据求平均。
% 直接对 dBsm 数值取算术平均；端点不足窗口时缩窗，不作周期拼接。
% 输出加 _both_smoothed_5deg 后缀，同名输出文件会被覆盖。

windowDeg = 5;
[fileNames, folder] = uigetfile('*.txt', ...
    '选择原始五列数据文件（可多选）', 'MultiSelect', 'on');
if ischar(fileNames)
    fileNames = {fileNames};
end

for fileIndex = 1:numel(fileNames)
    inputFile = fullfile(folder, fileNames{fileIndex});
    data = readmatrix(inputFile, 'FileType', 'text');
    angles = data(:, 1);

    smoothedData = data;
    smoothedData(:, 2:5) = movmean(data(:, 2:5), [windowDeg, 0], 1, ...
        'SamplePoints', angles, 'Endpoints', 'shrink');

    fprintf('\n文件：%s，后向平滑窗口：%g 度\n', fileNames{fileIndex}, windowDeg);
    for pairIndex = 1:2
        measuredColumn = 2 * pairIndex;
        simulationColumn = measuredColumn + 1;
        beforeRmse = sqrt(mean((data(:, measuredColumn) - ...
            data(:, simulationColumn)).^2));
        afterRmse = sqrt(mean((smoothedData(:, measuredColumn) - ...
            smoothedData(:, simulationColumn)).^2));
        fprintf('第 %d、%d 列：平滑前 RMSE=%.8f dB，平滑后 RMSE=%.8f dB\n', ...
            measuredColumn, simulationColumn, beforeRmse, afterRmse);
    end

    [~, baseName] = fileparts(fileNames{fileIndex});
    outputFile = fullfile(folder, [baseName, '_both_smoothed_5deg.txt']);
    writematrix(smoothedData, outputFile, 'Delimiter', 'tab');
    fprintf('已保存：%s\n', outputFile);
end

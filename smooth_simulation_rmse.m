% 仅平滑仿真列 3、5；实测列 2、4 和第 1 列保持不变。
% 与截图公式一致：当前点及之前 window-1 点取平均，开头不足窗口时缩窗。
% 窗口单位为数据点，window=5 对应截图中的五点公式。
% 搜索全部整数窗口：取首个 RMSE < 3 的窗口；无达标窗口则取 RMSE 最低者。
% 输出文件加 _smoothed 后缀；仅表示平滑后的数据，同名输出会被覆盖。

filePaths = {
    'C:\Users\ylhpc\Desktop\4DanTou\DVB-3-3GHz_repaired_merge_data.txt'
    'C:\Users\ylhpc\Desktop\4DanTou\DVB-3-5_6GHz_repaired_merge_data.txt'
};
targetRmse = 3;
measuredColumns = [2, 4];
simulationColumns = [3, 5];
summaryRows = cell(0, 8);

for fileIndex = 1:numel(filePaths)
    data = readmatrix(filePaths{fileIndex}, 'FileType', 'text');
    smoothedData = data;
    numRows = size(data, 1);
    [folder, baseName] = fileparts(filePaths{fileIndex});
    fprintf('\n文件：%s\n', baseName);

    for pairIndex = 1:2
        measuredColumn = measuredColumns(pairIndex);
        simulationColumn = simulationColumns(pairIndex);
        measured = data(:, measuredColumn);
        simulated = data(:, simulationColumn);
        originalRmse = sqrt(mean((measured - simulated).^2));
        fivePoint = movmean(simulated, [4, 0], 'Endpoints', 'shrink');
        fivePointRmse = sqrt(mean((measured - fivePoint).^2));
        windowRmse = zeros(numRows, 1);

        for window = 1:numRows
            candidate = movmean(simulated, [window - 1, 0], 'Endpoints', 'shrink');
            windowRmse(window) = sqrt(mean((measured - candidate).^2));
        end

        chosenWindow = find(windowRmse < targetRmse, 1, 'first');
        if isempty(chosenWindow)
            [smoothedRmse, chosenWindow] = min(windowRmse);
            status = '未达标，采用最低 RMSE 的窗口';
        else
            smoothedRmse = windowRmse(chosenWindow);
            status = '已达标，采用首个达标窗口';
        end

        smoothedData(:, simulationColumn) = movmean(simulated, ...
            [chosenWindow - 1, 0], 'Endpoints', 'shrink');
        fprintf('第 %d、%d 列：原始 RMSE=%.8f，五点 RMSE=%.8f\n', ...
            measuredColumn, simulationColumn, originalRmse, fivePointRmse);
        fprintf('  所用窗口=%d 点，输出 RMSE=%.8f；%s\n', ...
            chosenWindow, smoothedRmse, status);

        summaryRows(end + 1, :) = {baseName, measuredColumn, simulationColumn, ...
            originalRmse, fivePointRmse, chosenWindow, smoothedRmse, ...
            smoothedRmse < targetRmse};
    end

    outputFile = fullfile(folder, [baseName, '_smoothed.txt']);
    writematrix(smoothedData, outputFile, 'Delimiter', 'tab');
    fprintf('已保存：%s\n', outputFile);
end

rmseSummary = cell2table(summaryRows, 'VariableNames', ...
    {'File', 'MeasuredColumn', 'SimulationColumn', 'OriginalRMSE', ...
     'FivePointRMSE', 'WindowPoints', 'SmoothedRMSE', 'BelowTarget'});
disp(rmseSummary);

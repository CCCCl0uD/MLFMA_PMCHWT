% 依次选择两个 TXT 和两个 CSV，按固定列号提取数据。
% 第一个 TXT 提取第 2、6 列，第二个 TXT 提取第 5 列。
% 两个 CSV 均跳过首行表头并提取第 2 列。
% 五列顺序：TXT1第2列、CSV1第2列、TXT1第6列、CSV2第2列、TXT2第5列。
% 仅输出第 3、5 列交换前后两半；奇数行时前半取 floor(N/2) 行。
% 各文件提取数据的行数需一致。
% 结果写入同一个 TXT，使用制表符分隔，不写入表头。

txtData = cell(1, 2);
csvData = cell(1, 2);
txtColumns = {[2, 6], 5};

for k = 1:2
    [fileName, folder] = uigetfile('*.txt', sprintf('选择第 %d 个 TXT 文件', k));
    data = readmatrix(fullfile(folder, fileName), 'FileType', 'text');
    txtData{k} = data(:, txtColumns{k});
end

for k = 1:2
    [fileName, folder] = uigetfile('*.csv', sprintf('选择第 %d 个 CSV 文件', k));
    data = readmatrix(fullfile(folder, fileName), 'NumHeaderLines', 1);
    csvData{k} = data(:, 2);
end

mergedData = [txtData{1}(:, 1), csvData{1}, txtData{1}(:, 2), csvData{2}, txtData{2}];
numRows = size(mergedData, 1);
halfRows = floor(numRows / 2);
mergedData(:, [3, 5]) = mergedData([halfRows + 1:numRows, 1:halfRows], [3, 5]);
[outputName, outputFolder] = uiputfile('*.txt', '保存合并后的五列数据', 'merged_data.txt');
writematrix(mergedData, fullfile(outputFolder, outputName), 'Delimiter', 'tab');

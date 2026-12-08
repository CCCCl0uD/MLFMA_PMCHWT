param(
    [string]$ExePath = '',
    [string]$ConfigRoot = ''
)

$ErrorActionPreference = 'Stop'

# 未指定参数时，使用现有 Release 程序并弹窗选择配置总目录。
if ([string]::IsNullOrWhiteSpace($ExePath)) {
    $defaultExe = Join-Path $PSScriptRoot 'x64\Release\MLFMA.exe'
    if (Test-Path -LiteralPath $defaultExe -PathType Leaf) {
        $ExePath = $defaultExe
    }
    else {
        Add-Type -AssemblyName System.Windows.Forms
        $dialog = New-Object System.Windows.Forms.OpenFileDialog
        try {
            $dialog.Title = '请选择 MLFMA.exe'
            $dialog.Filter = '可执行文件 (*.exe)|*.exe'
            $dialog.InitialDirectory = $PSScriptRoot
            if ($dialog.ShowDialog() -ne [System.Windows.Forms.DialogResult]::OK) {
                Write-Host '已取消，未启动计算。'
                exit 0
            }
            $ExePath = $dialog.FileName
        }
        finally { $dialog.Dispose() }
    }
}

if ([string]::IsNullOrWhiteSpace($ConfigRoot)) {
    Add-Type -AssemblyName System.Windows.Forms
    $dialog = New-Object System.Windows.Forms.FolderBrowserDialog
    try {
        $dialog.Description = '请选择配置总目录：将运行其中及子目录内的 batch_config*.txt'
        $dialog.SelectedPath = $PSScriptRoot
        $dialog.ShowNewFolderButton = $false
        if ($dialog.ShowDialog() -ne [System.Windows.Forms.DialogResult]::OK) {
            Write-Host '已取消，未启动计算。'
            exit 0
        }
        $ConfigRoot = $dialog.SelectedPath
    }
    finally { $dialog.Dispose() }
}

# 命令行传入的相对路径统一以脚本所在目录为基准。
if (-not [System.IO.Path]::IsPathRooted($ExePath)) {
    $ExePath = Join-Path $PSScriptRoot $ExePath
}
if (-not [System.IO.Path]::IsPathRooted($ConfigRoot)) {
    $ConfigRoot = Join-Path $PSScriptRoot $ConfigRoot
}
$exe = Get-Item -LiteralPath $ExePath
$root = Get-Item -LiteralPath $ConfigRoot
if ($exe.PSIsContainer -or $exe.Extension -ine '.exe') {
    throw "不是有效的 EXE 文件：$ExePath"
}
if (-not $root.PSIsContainer) { throw "配置总目录不是文件夹：$ConfigRoot" }

$configs = @(Get-ChildItem -LiteralPath $root.FullName -File -Recurse -Filter 'batch_config*.txt' |
    Where-Object { $_.Extension -ieq '.txt' } |
    Sort-Object FullName)
if ($configs.Count -eq 0) {
    throw "目录及其子目录中没有 batch_config*.txt：$($root.FullName)"
}

$runName = '{0}_{1}' -f (Get-Date -Format 'yyyyMMdd_HHmmss'), ([guid]::NewGuid().ToString('N').Substring(0,8))
$logDir = Join-Path $PSScriptRoot (Join-Path 'outputs\batch_runs' $runName)
New-Item -ItemType Directory -Path $logDir -Force | Out-Null
$summaryFile = Join-Path $logDir 'summary.csv'
$configs.FullName | Set-Content -LiteralPath (Join-Path $logDir 'queue.txt') -Encoding UTF8

Write-Host "程序：$($exe.FullName)"
Write-Host "配置数量：$($configs.Count)，按完整路径排序，依次运行。"
Write-Host "日志目录：$logDir"

$results = @()
$hasProcessError = $false
for ($i = 0; $i -lt $configs.Count; $i++) {
    $config = $configs[$i]
    $prefix = '{0:D3}_{1}' -f ($i + 1), $config.BaseName
    $stdoutFile = Join-Path $logDir ($prefix + '_stdout.log')
    $stderrFile = Join-Path $logDir ($prefix + '_stderr.log')
    $startedAt = Get-Date
    $process = $null
    $exitCode = $null
    $status = 'LaunchFailed'
    $launchError = ''
    Write-Host "`n[$($i + 1)/$($configs.Count)] $($config.FullName)"

    try {
        # 每个配置独立启动一次，不覆盖或复制配置文件；原生输出分别保存。
        $process = Start-Process -FilePath $exe.FullName `
            -ArgumentList @('batch', ('"{0}"' -f $config.FullName)) `
            -WorkingDirectory $config.DirectoryName -WindowStyle Hidden -PassThru `
            -RedirectStandardOutput $stdoutFile -RedirectStandardError $stderrFile
        while (-not $process.WaitForExit(500)) { }
        $exitCode = $process.ExitCode
        $status = 'Exited'
        if ($exitCode -ne 0) { $hasProcessError = $true }
        Write-Host "进程退出码：$exitCode"
    }
    catch {
        $hasProcessError = $true
        $launchError = $_.Exception.Message
        Write-Warning "本项未正常完成，将继续下一项：$launchError"
    }
    finally {
        if ($null -ne $process) {
            try {
                if (-not $process.HasExited) { $process.Kill(); $process.WaitForExit() }
            }
            finally { $process.Dispose() }
        }
        $finishedAt = Get-Date
        $results += [pscustomobject]@{
            ConfigFile = $config.FullName
            StartedAt = $startedAt.ToString('yyyy-MM-dd HH:mm:ss')
            DurationSeconds = [math]::Round(($finishedAt - $startedAt).TotalSeconds, 2)
            ProcessStatus = $status
            ExitCode = $exitCode
            StdoutLog = $stdoutFile
            StderrLog = $stderrFile
            LaunchError = $launchError
        }
        $results | Export-Csv -LiteralPath $summaryFile -NoTypeInformation -Encoding UTF8
    }
}

Write-Host "`n批量队列执行完毕。汇总：$summaryFile"
Write-Host '退出码只表示进程状态；仿真任务是否全部成功，请结合求解器 RUN_LOG 日志判断。'
if ($hasProcessError) { exit 1 }
exit 0

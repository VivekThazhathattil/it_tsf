# Every 100 new paper questions: assemble, check build, render, sync, push. Stop by creating notes/papers/STOP.
$R='C:\Users\tvivek\it_tsf'; $Q='C:\Users\tvivek\qs_pages'; $last=0; $log="$R\notes\papers\autopush.log"
$env:GIT_TERMINAL_PROMPT=0; $env:GCM_INTERACTIVE='never'
function Cnt { (Get-ChildItem "$R\notes\papers\ch4*_p*.tex" -ErrorAction SilentlyContinue | ForEach-Object { (Select-String -Path $_.FullName -Pattern '\\begin\{qa\}' -AllMatches).Matches.Count } | Measure-Object -Sum).Sum }
while ($true) {
  if (Test-Path "$R\notes\papers\STOP") { break }
  $n=[int](Cnt)
  $busy=Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -match 'render\.py|git(\.exe)? .*push' -and $_.ProcessId -ne $PID }
  if ($n-$last -ge 100 -and -not $busy) {
    Set-Location $R; python scripts/assemble_papers.py *>> $log
    $b=python web/convert/build_model.py 2>&1 | Select-Object -Last 1; "$(Get-Date -f s) n=$n $b" | Add-Content $log
    if ($b -match 'errors 0') {
      python web/render.py 2>&1 | Select-Object -Last 1 | Add-Content $log
      robocopy "$R\site" $Q /MIR /XD .git /XF .nojekyll /NFL /NDL /NJH /NJS /NP | Out-Null
      Set-Location $Q; git add -A; git commit -q -m "Add papers questions ($n)" -m "Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>"
      git push origin main 2>&1 | Select-Object -Last 1 | Add-Content $log; $last=$n
    } else { "$(Get-Date -f s) build errors, skipped; will retry" | Add-Content $log }
  }
  Start-Sleep -Seconds 300
}

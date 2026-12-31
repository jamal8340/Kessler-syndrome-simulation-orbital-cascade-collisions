# Downloads the queries from docs/validation_v3/spacetrack/queries.tsv with YOUR account.
# The password is typed into the Windows credential dialog, sent once to
# www.space-track.org over HTTPS and never written to disk by this script.
# Existing files are skipped: Space-Track asks to download history only once.
#   -Sample   two queries only (parents and one batch of 50 objects): run this first
#   (none)    all first-year queries, without the sealed test set
#   -Year2    additionally the second year
#   -Sealed   only the Microsat-R test set; requires docs/validation_v3/frozen_model.json
param([switch]$Sample, [switch]$Year2, [switch]$Sealed)
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'   # the progress bar makes PowerShell 5.1 very slow
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
$root = Split-Path $PSScriptRoot -Parent
$site = 'https://www.space-track.org'
$out = Join-Path $root $(if ($Sealed) { 'results/lifetime/input/sealed' } else { 'results/lifetime/input/tle' })

if ($Sealed -and -not (Test-Path (Join-Path $root 'docs/validation_v3/frozen_model.json'))) {
    throw 'Test set stays sealed: docs/validation_v3/frozen_model.json does not exist yet.'
}
$todo = @(Get-Content (Join-Path $root 'docs/validation_v3/spacetrack/queries.tsv') | ForEach-Object {
    $name, $url = $_ -split "`t"
    # the session cookie goes only where these two checks allow
    if ($name -notmatch '^[a-z0-9_]+$' -or -not $url.StartsWith("$site/basicspacedata/query/class/gp_history/")) {
        throw "Rejected line in queries.tsv: $name"
    }
    $wanted = if ($Sealed) { $name -like 'sealed_*' }
              elseif ($Sample) { $name -in 'parents_iridium_cosmos', 'iridium_b01_y1' }
              else { $name -notlike 'sealed_*' -and ($Year2 -or $name -notlike '*_y2') }
    if ($wanted -and -not (Test-Path (Join-Path $out "$name.tle"))) {
        [pscustomobject]@{ Name = $name; Url = $url }
    }
})
if (-not $todo) { 'Nothing to download.'; return }
"$($todo.Count) queries to run."
New-Item -ItemType Directory -Force $out | Out-Null

$cred = Get-Credential -Message 'Space-Track account'
if (-not $cred) { throw 'No credentials given.' }
$body = @{ identity = $cred.UserName; password = $cred.GetNetworkCredential().Password }
try {
    $login = Invoke-WebRequest -UseBasicParsing -Method Post -Body $body -SessionVariable session `
        -Uri "$site/ajaxauth/login" -TimeoutSec 60
} finally { $body = $null; $cred = $null }
if ($login.Content -match 'Failed') { throw 'Login failed. Not retrying.' }
$total = 0
try {
    foreach ($q in $todo) {
        Start-Sleep -Seconds 15   # at most 4 per minute and 240 per hour (limits: 30 and 300)
        $part = Join-Path $out "$($q.Name).part"
        $clock = [Diagnostics.Stopwatch]::StartNew()
        # no retry: an error (also HTTP 429) stops the run
        Invoke-WebRequest -UseBasicParsing -WebSession $session -Uri $q.Url -OutFile $part -TimeoutSec 200
        $first = Get-Content $part -TotalCount 1
        if ($first -notmatch '^[01] ') { throw "Unexpected or empty answer for $($q.Name), see $part" }
        Move-Item $part (Join-Path $out "$($q.Name).tle")
        $mb = (Get-Item (Join-Path $out "$($q.Name).tle")).Length / 1MB
        $total += $mb
        '{0}: {1:n2} MB in {2:n0} s' -f $q.Name, $mb, $clock.Elapsed.TotalSeconds
    }
} finally {
    try { Invoke-WebRequest -UseBasicParsing -WebSession $session -Uri "$site/ajaxauth/logout" -TimeoutSec 60 | Out-Null }
    catch { 'Logout failed; the session expires by itself.' }
}
'Downloaded {0:n1} MB.' -f $total

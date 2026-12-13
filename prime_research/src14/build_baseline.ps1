# Run inside the prime_research directory using VS 2022 x64 developer PowerShell.
$ErrorActionPreference = 'Stop'
if (-not (Test-Path -LiteralPath 'lab/primecount91/CMakeLists.txt')) {
    git clone --depth 1 --branch v9.1 --single-branch https://github.com/kimwalisch/primecount.git lab/primecount91
}
if ((git -C lab/primecount91 rev-parse HEAD) -ne '3933e97981319503b62d86cce3ebe8127fda0c21') {throw 'different revision'}
Push-Location -LiteralPath lab/primecount91
try {
    foreach ($set in @('sieve','count')) {
        $base = if ($set -eq 'sieve') {'lib/primesieve'} else {'.'}
        $cm = Get-Content -LiteralPath "$base/CMakeLists.txt" -Raw
        $list = [regex]::Match($cm, '(?s)set\(LIB_SRC\s+(.+?)\)').Groups[1].Value
        $src = @($list.Trim() -split '\s+' | ForEach-Object {"$base/$_"})
        $obj = "../pcobj-$set"
        New-Item -ItemType Directory -Path $obj -Force | Out-Null
        cl.exe /nologo /O2 /EHsc /std:c++17 /arch:AVX2 /utf-8 /MP5 /MD /DNDEBUG /c "/Fo$obj/" "/I$base/include" "/I$base/src" /Ilib/primesieve/include $src
        if ($LASTEXITCODE -ne 0) {throw 'could not compile'}
    }
    link.exe synchronization.lib /nologo /DLL /OUT:../pc91.dll /EXPORT:primecount_pi /EXPORT:primecount_nth_prime /EXPORT:primecount_set_num_threads /EXPORT:primesieve_count_primes /EXPORT:primesieve_set_num_threads /EXPORT:primesieve_generate_primes /EXPORT:primesieve_free ../pcobj-count/*.obj ../pcobj-sieve/*.obj
    if ($LASTEXITCODE -ne 0) {throw 'could not link'}
} finally { Pop-Location }

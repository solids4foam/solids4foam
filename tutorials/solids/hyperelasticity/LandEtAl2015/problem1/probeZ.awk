# Deformed z coordinate (mm) of a probed mesh point, from the final
# displacement (m) of a solidPointDisplacement file, with the columns
# Time Dx Dy Dz magD:
#
#     awk -v z0=<initial z of the point in mm> -f probeZ.awk <file>
#
# Blank and comment lines are skipped. A malformed or nonnumeric data line,
# or a file without data, is an error: a message on stderr and exit status 1.
# regressionTest.sh checks this reader on small fixtures. problem1 and problem3
# hold identical copies, which problem3's regressionTest.sh checks

BEGIN {
    num = "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
    if (z0 !~ num)
    {
        print "probeZ.awk: set the initial z with -v z0=<mm>" > "/dev/stderr"
        bad = 1
        exit 1
    }
}

/^[ \t]*$/ || /^[ \t]*#/ {next}

{
    ok = (NF == 5)
    for (i = 1; ok && i <= NF; i++)
    {
        ok = ($i ~ num)
    }
    if (!ok)
    {
        printf "%s: malformed data line %d\n", FILENAME, FNR > "/dev/stderr"
        bad = 1
        exit 1
    }
    dz = $4
    n++
}

END {
    if (bad)
    {
        exit 1
    }
    if (!n)
    {
        printf "%s: no data\n", FILENAME > "/dev/stderr"
        exit 1
    }
    printf "%.4f", z0 + 1000*dz
}

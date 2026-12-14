# Run from this directory, with the same gap executable on PATH.
# gap -q -A -T -x 2048 run-hap.g < /dev/null
# Keep optional package notices out of the numeric report.
S72Info := InfoLevel(InfoWarning);;
SetInfoLevel(InfoWarning, 0);
LoadPackage("transgrp", false);;  # Used when loading HAP with GAP -A
S72Loaded := LoadPackage("hap", false);;
SetInfoLevel(InfoWarning, S72Info);
if S72Loaded <> true then
    Error("The HAP package is required for parallel evaluation");
fi;
S72Worker := true;;
Read("check_S72.g");

RunHAP72 := function(n)
    local children, parts;
    if not IsPosInt(n) then Error("Expected a positive process count"); fi;
    # HAP reads GAP's displayed result. Preserve all digits of the packed
    # polynomial in the children, including integers over 8,000 bits.
    children := List([1..n], i -> ChildProcess([
        "-A", "-m", "248m", "-o", "850m", "-x", "2048",
        "-c", "SetUserPreference(\"MaxBitsIntView\",0); S72Worker:=true; Read(\"check_S72.g\");"
    ]));
    parts := ParallelList(List([1..n], i -> [i,n]), "Batch72", children);
    Perform(children, ChildClose);
    Report72(parts);
end;;

RunHAP72(6);

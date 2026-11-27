"""The complete list of changes that turn the original fifo-mode scripts into the persistent-mode scripts.

setup_runtree.py applies them as exact-string replacements (every 'old' text must occur exactly once in the
original file) and writes the resulting unified diffs next to the derived scripts. Nothing else distinguishes
the derived scripts from the originals; the system-call mode runs the original files unchanged.

Every edit has an 'id', a 'why' (quoted in the README), the 'old' text and the 'new' text. The helper
functions whose names start with pphj are defined in persist_common.wl: they only read clocks and memory
counters and append records to a file; they never touch a variable of the old code.

Kinds of edits:
  source   the list of requests replaces the named pipe;
  robust   a failing point must not kill or derail the persistent kernel;
  flag     the per-request reset of the global delete flag;
  once     static data are loaded once per kernel instead of once per request (can be switched off);
  probe    measurement only.
"""

# --------------------------------------------------------------------------------------------------------
# expew_fifo.wls -> expew_persistent.wls
# --------------------------------------------------------------------------------------------------------
EXPEW_PERSISTENT = [
    {
        "id": "ew-1 (robust, flag)",
        "why": "PrintAndSaveErrorAbort ends with If[$script,Quit[],Abort[]] and ExpCan4_Reg.wl sets "
        "$script=True, so in the original fifo script the first failing point terminates the listener (the old "
        "grid filler coped by restarting its listeners every 30 minutes). With $script=False the failing request "
        "is aborted and the kernel continues. $delQ=True moves into the request loop (edit ew-3).",
        "old": "$grid=False;\n$Verbose=False;\n$delQ=True;\n",
        "new": "$grid=False;\n$Verbose=False;\n$script=False;\n",
    },
    {
        "id": "ew-2 (source, once)",
        "why": "The requests are read from a file (one line per request: id s t mH mV outfile) instead of a "
        "named pipe that the original polls once per second through an external 'cat' process. Static data are "
        "loaded here, once, when preloading is requested: per boson and family the differential-equation "
        "matrix, the derived letter lists and the index of grid points, and the form-factor expressions.",
        "old": "fifoFilename=ToString[$ScriptCommandLine[[-1]]];\n",
        "new": "(* pp_hj persistent mode: requests from a list, static data loaded once *)\n"
        "$PreloadQ=(pphjPreloadBosons=!={});\n"
        "If[$PreloadQ,\n"
        "$LoadOnlyQ=True;\n"
        "Do[$Mass=pphjBoson;Do[FileTag=famName;Get[\"expewmi_persistent.m\"],{famName,{\"Planar_EW1\",\"NP_EW1\"}}],{pphjBoson,pphjPreloadBosons}];\n"
        "SetDirectory[basedir];\n"
        "Get[\"FFlist.mx\"];\n"
        "$LoadOnlyQ=False;\n"
        "];\n"
        "pphjStartup[];\n",
    },
    {
        "id": "ew-3 (source, flag, robust, probe)",
        "why": "Loop over the request list instead of 'While[True, read the pipe]'. $delQ=True is set per "
        "request: the original sets it once before the loop while expewmi_fifo.m clears it whenever a requested "
        "point is already on the grid, after which that kernel would never again delete its temporary boundary "
        "files. saveQ=True is set per request for the same reason: PrintAndSaveErrorAbort clears it, which was "
        "irrelevant while a failure also ended the kernel, but would stop every later request of a surviving "
        "kernel from writing (and then reading) its boundary values. CheckAbort confines a failure to its "
        "request; TimeConstrained applies the per-request time limit that the old grid filler enforced from "
        "outside (700 s). pphjBegin/MaxMemoryUsed are probes.",
        "old": "While[True,\n\n\n\nfifoin={};\nWhile[\n"
        "Length[fifoin]=!=lenfifoin&&(Head/@fifoin)=!=ConstantArray[String, lenfifoin],\n"
        "fifoproc=StartProcess[{\"cat\",fifoFilename}];\n"
        "While[ProcessStatus[fifoproc]===\"Running\",Pause[1]];\n"
        "fifoin=StringSplit[ReadString[fifoproc]];\n"
        "KillProcess[fifoproc]\n"
        "];\n",
        "new": "Do[\n\nfifoin=Rest[pphjRequests[[pphjI]]];\n$delQ=True;\nsaveQ=True;\npphjBegin[pphjRequests[[pphjI]]];\n"
        "pphjPeak=MaxMemoryUsed[CheckAbort[TimeConstrained[\n",
    },
    {
        "id": "ew-4 (once)",
        "why": "Use the derived per-family script (edits mi-1 to mi-6).",
        "old": "Get[\"expewmi_fifo.m\"];\n",
        "new": "Get[\"expewmi_persistent.m\"];\n",
    },
    {
        "id": "ew-5 (once, probe)",
        "why": "The original reloads the 3.6 MB form-factor expressions for every request; they never change. "
        "pphjMark only stores a time stamp.",
        "old": "print[\"loading FF \",Date[]];\n\nGet[\"FFlist.mx\"];\n",
        "new": "pphjMark[\"transports_done\"];\nprint[\"loading FF \",Date[]];\n\n"
        "If[!(TrueQ[$PreloadQ]&&ListQ[fflist]),Get[\"FFlist.mx\"]];\n",
    },
    {
        "id": "ew-6 (probe)",
        "why": "Time stamp after the numerical evaluation of the form factors; it also tells the record writer "
        "that fflistn belongs to this request.",
        "old": "print[\"n ff done\"];\n",
        "new": "print[\"n ff done\"];\npphjMark[\"ff_done\"];\n",
    },
    {
        "id": "ew-7 (source, robust, probe)",
        "why": "End of the request loop. After an abort or a time-out the working directory is restored "
        "(pphjAborted), because the old code changes into the family directory and would not find its own "
        "scripts for the next request. pphjEnd appends the measurement record.",
        "old": "Run[\"python3 -c \\\"open('\"<>outFilename<>\"','w').write('\"<>outString<>\"');\\\"\"];\n\n];\n",
        "new": "Run[\"python3 -c \\\"open('\"<>outFilename<>\"','w').write('\"<>outString<>\"');\\\"\"];\n\n"
        ",pphjTimeLimit,pphjTimedOut[]],pphjAborted[]]];\n"
        "pphjEnd[pphjPeak];\n"
        ",{pphjI,Length@pphjRequests}];\n"
        "pphjFinish[];\n",
    },
]

# --------------------------------------------------------------------------------------------------------
# expewmi_fifo.m -> expewmi_persistent.m
# --------------------------------------------------------------------------------------------------------
_EW_CACHE = "{matrix,tominimalvars,atilde,preCanfuncList,dimbasis,DEFactors,DEFactorsRat,AlgebraicArguments}"

EXPEWMI_PERSISTENT = [
    {
        "id": "mi-1 (once)",
        "why": "Start of the block that reads atilde_<family>.txt and preCan_functions_<family>.txt and derives "
        "the letter lists. The original executes it for every family of every request; with preloading it "
        "runs once per family and kernel.",
        "old": "matrix=Get[(\"atilde_\"<>FileTag<>\".txt\")];\n",
        "new": "If[!(TrueQ[$PreloadQ]&&ListQ[$famCache[FileTag]]),\nmatrix=Get[(\"atilde_\"<>FileTag<>\".txt\")];\n",
    },
    {
        "id": "mi-2 (once)",
        "why": "End of that block: store the eight results, or restore them from the store.",
        "old": "AlgebraicArguments=Cases[atilde,a_^r_Rational:>Expand[a],Infinity]//Union;\n",
        "new": "AlgebraicArguments=Cases[atilde,a_^r_Rational:>Expand[a],Infinity]//Union;\n"
        "$famCache[FileTag]=" + _EW_CACHE + ";\n,\n" + _EW_CACHE + "=$famCache[FileTag];\n];\n",
    },
    {
        "id": "mi-3 (once)",
        "why": "The index of grid points of the boson (16300 exact points, about 1 MB of text) is parsed once "
        "per family, boson and kernel instead of for every request.",
        "old": "RegionLabel=$Mass;\nImportBCRegion[];\n",
        "new": "RegionLabel=$Mass;\n"
        "If[TrueQ[$PreloadQ]&&ListQ[$bcCache[FileTag,RegionLabel]],bclist=$bcCache[FileTag,RegionLabel],"
        "ImportBCRegion[];$bcCache[FileTag,RegionLabel]=bclist];\n",
    },
    {
        "id": "mi-4 (once, probe)",
        "why": "The transports are skipped while preloading ($LoadOnlyQ). pphjT0 is a time stamp.",
        "old": "time=(\n\nDo[\n\nprint[RegionLabel];\n\np1=p1li[[iip1]];\nSetp0[];\n",
        "new": "If[!TrueQ[$LoadOnlyQ],\ntime=(\n\nDo[\n\nprint[RegionLabel];\n\np1=p1li[[iip1]];\n"
        "pphjT0=AbsoluteTime[];\nSetp0[];\n",
    },
    {
        "id": "mi-5 (probe)",
        "why": "Record a requested point that is already on the grid (no transport).",
        "old": "print[\"Already computed\"];\n$delQ=False;\n",
        "new": "print[\"Already computed\"];\npphjTransport[FileTag,iip1,p0,p1,0,Null,Null,pphjT0];\n$delQ=False;\n",
    },
    {
        "id": "mi-6 (probe)",
        "why": "Record one transport: start point, end point, number of expansion segments, error estimates "
        "and elapsed time (including the write of the boundary file).",
        "old": "If[saveQ,SaveResRegion[]];\n",
        "new": "If[saveQ,SaveResRegion[]];\npphjTransport[FileTag,iip1,p0,p1,Length@pli,delta0,delta,pphjT0];\n",
    },
    {
        "id": "mi-7 (once, probe)",
        "why": "Close the If of mi-4 and record the time of the family.",
        "old": "print[\"done in :\",time];\n",
        "new": "print[\"done in :\",time];\npphjFamily[FileTag,time];\n];\n",
    },
]

# --------------------------------------------------------------------------------------------------------
# exphj1l.wls -> exphj1l_persistent.wls  (the old code has no fifo variant of the one-loop script)
# --------------------------------------------------------------------------------------------------------
EXPHJ1L_PERSISTENT = [
    {
        "id": "hj-1 (robust)",
        "why": "ExpCan3_Resc.m ends PrintAndSaveErrorAbort with Quit[]. As expew_fifo.wls does for the "
        "two-loop code, the function is redefined after loading the package, identical except that it aborts "
        "the request instead of quitting the kernel.",
        "old": "Get[$myImportPath<>\"/ExpCan3_Resc.m\"];\n",
        "new": "Get[$myImportPath<>\"/ExpCan3_Resc.m\"];\n\n"
        "PrintAndSaveErrorAbort[text_]:=(\n"
        "Print[\"Error\"];\n"
        "Print[text<>\": \"<>ToString[p0->p1//InputForm//ToString]];\n"
        "Print[\"Error_\"];\n"
        "PutAppend[text<>\": \"<>ToString[p0->p1//InputForm//ToString],ErrorLogFile];\n"
        "Abort[]\n"
        ")\n",
    },
    {
        "id": "hj-2 (source, once, robust, probe)",
        "why": "Loop over the request list (one line per request: id s t mH mT) instead of one point from the "
        "command line; static data are loaded once when preloading is requested; failures and time-outs are "
        "confined to their request.",
        "old": "Do[kinvars[ii]=Rationalize[SetPrecision[ImportString[$ScriptCommandLine[[ii+1]],\"CSV\"],32][[1,1]],10^-32],{ii,myVars}];\n",
        "new": "(* pp_hj persistent mode: requests from a list, static data loaded once *)\n"
        "$PreloadQ=(pphjPreloadBosons=!={});\n"
        "If[$PreloadQ,\n"
        "$LoadOnlyQ=True;\n"
        "precinput=16;\n"
        "Get[basedir<>\"/HJ1L/HJ1L_persistent.m\"];\n"
        "SetDirectory[basedir];\n"
        "fflist=Get[\"FFlist_HJ1L.txt\"];\n"
        "$LoadOnlyQ=False;\n"
        "];\n"
        "pphjStartup[];\n"
        "Do[\n\nfifoin=Rest[pphjRequests[[pphjI]]];\npphjBegin[pphjRequests[[pphjI]]];\n"
        "pphjPeak=MaxMemoryUsed[CheckAbort[TimeConstrained[\n\n"
        "Do[kinvars[ii]=Rationalize[SetPrecision[ImportString[fifoin[[ii]],\"CSV\"],32][[1,1]],10^-32],{ii,myVars}];\n",
    },
    {
        "id": "hj-3 (once)",
        "why": "Use the derived family script (edits hm-1 to hm-6).",
        "old": "Get[basedir<>\"/\"<>FileTagP<>\"/\"<>FileTagP<>\".m\"];\n",
        "new": "Get[basedir<>\"/\"<>FileTagP<>\"/\"<>FileTagP<>\"_persistent.m\"];\n",
    },
    {
        "id": "hj-4 (once, probe)",
        "why": "The form-factor expressions are read once per kernel when preloading is on.",
        "old": "fflist=Get[\"FFlist_HJ1L.txt\"];\n",
        "new": "pphjMark[\"transports_done\"];\nIf[!(TrueQ[$PreloadQ]&&ListQ[fflist]),fflist=Get[\"FFlist_HJ1L.txt\"]];\n",
    },
    {
        "id": "hj-5 (source, probe)",
        "why": "The original statement has no terminating semicolon, which is harmless at the top level of a "
        "script but would multiply it with the next statement inside the request loop. pphjMark stores a time "
        "stamp and flags fflistn as belonging to this request.",
        "old": "Print[\"points evaluated: \", p1li//N]\n",
        "new": "pphjMark[\"ff_done\"];\nPrint[\"points evaluated: \", p1li//N];\n",
    },
    {
        "id": "hj-6 (source, robust, probe)",
        "why": "End of the request loop (see ew-7).",
        "old": "Print[\"END_OUTPUT_STREAM\"];\n",
        "new": "Print[\"END_OUTPUT_STREAM\"];\n\n"
        ",pphjTimeLimit,pphjTimedOut[]],pphjAborted[]]];\n"
        "pphjEnd[pphjPeak];\n"
        ",{pphjI,Length@pphjRequests}];\n"
        "pphjFinish[];\n",
    },
]

# --------------------------------------------------------------------------------------------------------
# HJ1L/HJ1L.m -> HJ1L/HJ1L_persistent.m
# --------------------------------------------------------------------------------------------------------
_HJ_CACHE = "{matrix,tominimalvars,atilde,preCanfuncList,dimbasis,DEFactors}"

HJ1L_PERSISTENT = [
    {
        "id": "hm-1 (once)",
        "why": "Start of the block that reads the differential-equation data (see mi-1).",
        "old": "matrix=Get[(\"atilde_\"<>FileTag<>\".txt\")]//Expand;\n",
        "new": "If[!(TrueQ[$PreloadQ]&&ListQ[$famCache[FileTag]]),\nmatrix=Get[(\"atilde_\"<>FileTag<>\".txt\")]//Expand;\n",
    },
    {
        "id": "hm-2 (once)",
        "why": "End of that block: store the six results, or restore them from the store.",
        "old": "DEFactors=Join[Cases[atilde,Log[a_]:>a,Infinity],Cases[atilde,Sqrt[a_]:>a,Infinity]]//Union;\n",
        "new": "DEFactors=Join[Cases[atilde,Log[a_]:>a,Infinity],Cases[atilde,Sqrt[a_]:>a,Infinity]]//Union;\n"
        "$famCache[FileTag]=" + _HJ_CACHE + ";\n,\n" + _HJ_CACHE + "=$famCache[FileTag];\n];\n",
    },
    {
        "id": "hm-3 (once, probe)",
        "why": "The transports are skipped while preloading; pphjT0 is a time stamp.",
        "old": "time=(\n\nDo[\n\nCont=1;\n\np1=setp1;\n",
        "new": "If[!TrueQ[$LoadOnlyQ],\ntime=(\n\nDo[\n\nCont=1;\n\np1=setp1;\npphjT0=AbsoluteTime[];\n",
    },
    {
        "id": "hm-4 (probe)",
        "why": "Record a requested point that is already on the grid.",
        "old": "If[p0 === p1, print[\"Already computed\"];Goto[skip]];\n",
        "new": "If[p0 === p1, print[\"Already computed\"];pphjTransport[FileTag,Automatic,p0,p1,0,Null,Null,pphjT0];Goto[skip]];\n",
    },
    {
        "id": "hm-5 (probe)",
        "why": "Record one transport (see mi-6).",
        "old": "SaveRes[];\n",
        "new": "SaveRes[];\npphjTransport[FileTag,Automatic,p0,p1,Length@pli,delta0,delta,pphjT0];\n",
    },
    {
        "id": "hm-6 (once, probe)",
        "why": "Close the If of hm-3 and record the time of the family.",
        "old": "print[\"done in :\",time];\n",
        "new": "print[\"done in :\",time];\npphjFamily[FileTag,time];\n];\n",
    },
]

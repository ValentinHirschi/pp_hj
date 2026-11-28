(* pp_hj baseline, persistent mode: request list and measurement probes used by the derived scripts
   expew_persistent.wls and exphj1l_persistent.wls (see old_code_edits.py for every place they are called).

   Nothing here changes a variable of the old code, with two exceptions that restore state the old code
   itself relies on: after an abort or a time-out the working directory is set back to the script directory
   (pphjAborted, pphjTimedOut), and for the one-loop script the grid directory can be reset to its pristine
   content before each request (pphjResetHook), because that script appends every evaluated point to its grid.

   Environment:
     PPHJ_OLD_REQUESTS     file with one request per line: id followed by the script arguments
     PPHJ_OLD_RECORDS      file that receives one JSON record per line (start-up, each request, finish)
     PPHJ_OLD_PRELOAD      "WZ", "W", "Z" (two-loop), "top" (one-loop) or "none": static data to load once
     PPHJ_OLD_TIMEOUT      per-request time limit in seconds (default 700, the old grid filler's value)
     PPHJ_OLD_HJ1L_RESET   "1": reset the one-loop grid before each request (default), "0": let it grow
     PPHJ_OLD_CLEAR_CACHE  "1": call ClearSystemCache[] after each request, outside the timed region. The
                           kernel's memory otherwise grows with every new point, because Mathematica keeps
                           results of symbolic and numerical operations in internal caches (default "0":
                           the behaviour of the old code) *)

pphjRequests = Select[StringSplit /@ StringSplit[ReadString[Environment["PPHJ_OLD_REQUESTS"]], "\n"], Length[#] > 1 &];
pphjRecordFile = Environment["PPHJ_OLD_RECORDS"];
pphjPreloadBosons = Switch[Environment["PPHJ_OLD_PRELOAD"],
  "WZ", {"W", "Z"}, "W", {"W"}, "Z", {"Z"}, "top", {"top"}, _, {}];
pphjTimeLimit = If[StringQ[Environment["PPHJ_OLD_TIMEOUT"]], ToExpression[Environment["PPHJ_OLD_TIMEOUT"]], 700];
pphjPid = ToString[$ProcessID];
pphjClearCache = (Environment["PPHJ_OLD_CLEAR_CACHE"] === "1");

(* One JSON record per line; the file is opened and closed for every record so that a watchdog sees it. *)
pphjAppend[record_Association] := Module[{stream = OpenAppend[pphjRecordFile, PageWidth -> Infinity]},
  WriteString[stream, ExportString[record, "RawJSON", "Compact" -> True], "\n"]; Close[stream]];
pphjNum[x_] := If[NumericQ[x], N[x], Null];

(* CPU time and resident memory of this process from /proc: user and system time of the whole process and
   of the main thread alone (clock ticks of 1/100 s), VmRSS and VmHWM in kB. *)
pphjTicks[file_] := Module[{text = Quiet[ReadString[file]], fields},
  If[!StringQ[text], {Null, Null},
    fields = StringSplit[Last[StringSplit[text, ") "]]];
    {FromDigits[fields[[12]]]/100., FromDigits[fields[[13]]]/100.}]];
pphjKb[text_, key_] := First[StringCases[text, key ~~ ":" ~~ Whitespace ~~ d : DigitCharacter .. :> FromDigits[d]], Null];
pphjProc[] := Module[{all = pphjTicks["/proc/" <> pphjPid <> "/stat"],
    main = pphjTicks["/proc/" <> pphjPid <> "/task/" <> pphjPid <> "/stat"],
    status = Quiet[ReadString["/proc/" <> pphjPid <> "/status"]]},
  <|"user" -> all[[1]], "sys" -> all[[2]], "main_user" -> main[[1]], "main_sys" -> main[[2]],
    "rss" -> If[StringQ[status], pphjKb[status, "VmRSS"], Null],
    "hwm" -> If[StringQ[status], pphjKb[status, "VmHWM"], Null]|>];
pphjDiff[a_, b_] := If[NumericQ[a] && NumericQ[b], b - a, Null];

(* Probe: remember what the old code appends to its error log (the reason of an abort). *)
pphjError = Null;
Unprotect[PutAppend];
PutAppend[pphjE_, pphjF_String] /; (!TrueQ[pphjInPut] && StringEndsQ[pphjF, "err_log.txt"]) :=
  Block[{pphjInPut = True}, pphjError = StringTake[ToString[pphjE, InputForm], UpTo[600]]; PutAppend[pphjE, pphjF]];
Protect[PutAppend];

(* One-loop script only: reset its growing grid to the pristine state before each request. *)
pphjResetHook[] := Null;
If[Environment["PPHJ_OLD_HJ1L_RESET"] === "1" && StringQ[Environment["PPHJ_OLD_HJ1L_DIR"]],
  pphjHjDir = Environment["PPHJ_OLD_HJ1L_DIR"];
  pphjHjExists = FileNameJoin[{pphjHjDir, "HJ1L", "Exists", "Exists_BClist_HJ1L_plist.txt"}];
  pphjHjPristineText = ReadString[pphjHjExists];
  pphjHjPristineFiles = FileNames["*", FileNameJoin[{pphjHjDir, "HJ1L", "BClist"}]];
  pphjResetHook[] := Module[{stream = OpenWrite[pphjHjExists]},
    WriteString[stream, pphjHjPristineText]; Close[stream];
    Scan[DeleteFile, Complement[FileNames["*", FileNameJoin[{pphjHjDir, "HJ1L", "BClist"}]], pphjHjPristineFiles]]]];

pphjStartup[] := Module[{proc = pphjProc[]},
  ExportString[<|"a" -> 1|>, "RawJSON"];
  pphjAppend[<|"type" -> "startup", "version" -> $Version, "pid" -> $ProcessID,
    "boot_s" -> pphjBoot, "ready_s" -> SessionTime[], "cpu_s" -> TimeUsed[],
    "preload" -> pphjPreloadBosons, "time_limit_s" -> pphjTimeLimit, "n_requests" -> Length[pphjRequests],
    "mem_in_use_bytes" -> MemoryInUse[], "session_max_bytes" -> MaxMemoryUsed[],
    "vm_rss_kb" -> proc["rss"], "vm_hwm_kb" -> proc["hwm"],
    "process_user_s" -> proc["user"], "process_sys_s" -> proc["sys"]|>]];

pphjBegin[request_] := (
  pphjId = First[request]; pphjStatus = "ok"; pphjError = Null; pphjFFDone = False;
  pphjTransports = {}; pphjFamilies = {}; pphjMarks = <||>;
  pphjResetHook[];
  pphjP0 = pphjProc[]; pphjC0 = TimeUsed[]; pphjW0 = AbsoluteTime[];);

pphjMark[name_] := (pphjMarks[name] = AbsoluteTime[] - pphjW0; If[name === "ff_done", pphjFFDone = True];);

pphjTransport[family_, crossing_, from_, to_, segments_, delta0_, delta_, t0_] :=
  AppendTo[pphjTransports, <|"family" -> family,
    "crossing" -> If[IntegerQ[crossing], crossing, Count[pphjTransports, t_ /; t["family"] === family] + 1],
    "from" -> ToString[from, InputForm], "to" -> ToString[to, InputForm],
    "from_float" -> N[from], "to_float" -> N[to], "distance" -> N[Norm[N[to - from, 30]]],
    "segments" -> segments, "delta0" -> pphjNum[delta0], "delta" -> pphjNum[delta],
    "wall_s" -> AbsoluteTime[] - t0|>];

pphjFamily[family_, seconds_] := AppendTo[pphjFamilies, <|"family" -> family, "transport_wall_s" -> seconds|>];

pphjAborted[] := (pphjStatus = "aborted"; SetDirectory[basedir];);
pphjTimedOut[] := (pphjStatus = "timeout"; SetDirectory[basedir];);

pphjEnd[peak_] := Module[{wall = AbsoluteTime[] - pphjW0, cpu = TimeUsed[] - pphjC0, proc = pphjProc[], values = Null},
  If[pphjStatus === "ok" && !pphjFFDone, pphjStatus = "incomplete"];
  If[pphjStatus === "ok",
    values = Join[
      Table[ToString[CForm[Re[fflistn[[ii]]]]], {ii, Length[fflistn]}],
      Table[ToString[CForm[Im[fflistn[[ii]]]]], {ii, Length[fflistn]}]]];
  pphjAppend[<|"type" -> "request", "index" -> pphjI, "id" -> pphjId, "args" -> Rest[pphjRequests[[pphjI]]],
    "status" -> pphjStatus, "error" -> pphjError, "values" -> values,
    "wall_s" -> wall, "cpu_s" -> cpu,
    "process_user_s" -> pphjDiff[pphjP0["user"], proc["user"]], "process_sys_s" -> pphjDiff[pphjP0["sys"], proc["sys"]],
    "main_thread_user_s" -> pphjDiff[pphjP0["main_user"], proc["main_user"]],
    "main_thread_sys_s" -> pphjDiff[pphjP0["main_sys"], proc["main_sys"]],
    "peak_bytes_during" -> If[IntegerQ[peak], peak, Null], "mem_in_use_bytes" -> MemoryInUse[],
    "session_max_bytes" -> MaxMemoryUsed[], "vm_rss_kb" -> proc["rss"], "vm_hwm_kb" -> proc["hwm"],
    "marks" -> pphjMarks, "families" -> pphjFamilies, "transports" -> pphjTransports|>];
  If[pphjClearCache, ClearSystemCache[]]];

pphjFinish[] := Module[{proc = pphjProc[]},
  pphjAppend[<|"type" -> "finish", "session_s" -> SessionTime[], "cpu_s" -> TimeUsed[],
    "session_max_bytes" -> MaxMemoryUsed[], "mem_in_use_bytes" -> MemoryInUse[],
    "vm_rss_kb" -> proc["rss"], "vm_hwm_kb" -> proc["hwm"],
    "process_user_s" -> proc["user"], "process_sys_s" -> proc["sys"]|>]];

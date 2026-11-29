(* pp_hj baseline: stage profiler for the old code (see PROFILE.md in this directory).

   profile_stages.py writes instrumented copies of the old scripts into a separate run tree and copies this
   file next to them. The copies differ from the scripts of the baseline run tree only by inserted calls of
   the functions defined here; profile_stages.py checks that the insertions are the only difference. The
   functions read clocks and read (never assign) variables of the old code, and append JSON records to a
   file.

   Accounting. profSwitch[name] ends the running stage and starts the stage `name`, so every second between
   the start and the end of a request is attributed to exactly one stage, whatever the control flow (the
   old code jumps with Goto and leaves with Abort[]). Wall time (AbsoluteTime) and CPU time of the kernel
   (TimeUsed) are accumulated per request, per transport (one integral family at one crossing) and per
   expansion segment of a transport. Probes that compute something (the precision of an expression, its
   size) run in the stage "_probe", which is reported but is not part of the old code's cost. Stages whose
   names start with "_" are not old-code work: "_init" (before the first stage), "_probe", "_after" (after
   the end of the request body: the request record of the persistent loader and this profiler's own
   output), "_idle".

   Records (one JSON object per line):
     startup  persistent mode: the stages of the kernel's one-off loading, before the first request;
     request  one per request (persistent) or per call (system-call mode).

   Output file: $PPHJ_PROFILE_OUT if set; otherwise $PPHJ_OLD_RECORDS <> ".stages.jsonl" (persistent mode)
   or $PPHJ_OLD_META <> ".stages.jsonl" (system-call mode); otherwise profile_stages.jsonl in the working
   directory of the kernel. *)

profFile = Which[
  StringQ[Environment["PPHJ_PROFILE_OUT"]], Environment["PPHJ_PROFILE_OUT"],
  StringQ[Environment["PPHJ_OLD_RECORDS"]], Environment["PPHJ_OLD_RECORDS"] <> ".stages.jsonl",
  StringQ[Environment["PPHJ_OLD_META"]], Environment["PPHJ_OLD_META"] <> ".stages.jsonl",
  True, FileNameJoin[{Directory[], "profile_stages.jsonl"}]];

(* ------------------------------------------------------------------------------------------- values *)
profNum[v_] := Module[{x = Quiet[N[v, MachinePrecision]]},
  If[MachineNumberQ[x] && Head[x] === Real, x, ToString[x, InputForm]]];
profJ[v_] := Which[
  v === Null, Null,
  StringQ[v] || IntegerQ[v] || v === True || v === False, v,
  v === Infinity, "Infinity",
  v === MachinePrecision, "MachinePrecision",
  ListQ[v], profJ /@ v,
  AssociationQ[v], profJ /@ v,
  NumericQ[v], profNum[v],
  True, StringTake[ToString[v, InputForm], UpTo[200]]];

profAppend[record_Association] := Module[{stream = OpenAppend[profFile, PageWidth -> Infinity]},
  WriteString[stream, ExportString[profJ[record], "RawJSON", "Compact" -> True], "\n"]; Close[stream]];

(* -------------------------------------------------------------------------------------------- state *)
SetAttributes[profAdd, HoldFirst];
profAdd[assoc_, key_, value_] := (assoc[key] = Lookup[assoc, key, 0] + value);

profResetRequest[] := (
  profRW = <||>; profRC = <||>; profRN = <||>; profRNotes = <||>; profRTicks = <||>;
  profTOpen = False; profSOpen = False; profTransports = {}; profSegs = {};);
profResetRequest[];
profMode = "unknown"; profChannel = "unknown"; profId = Null;
profStage = "_init"; profT = AbsoluteTime[]; profC = TimeUsed[];

(* End the running stage (its time goes to every open level) and start `name`. *)
profSwitch0[name_String, countQ_] := Module[{t = AbsoluteTime[], c = TimeUsed[], dt, dc},
  dt = t - profT; dc = c - profC;
  profAdd[profRW, profStage, dt]; profAdd[profRC, profStage, dc];
  If[profTOpen, profAdd[profTW, profStage, dt]; profAdd[profTC, profStage, dc]];
  If[profSOpen, profAdd[profSW, profStage, dt]; profAdd[profSC, profStage, dc]];
  If[countQ, profAdd[profRN, name, 1]];
  profStage = name; profT = t; profC = c;
  Null];
profSwitch[name_String] := profSwitch0[name, True];
profFlush[] := profSwitch0[profStage, False];

(* Notes (values) and ticks (counters) go to the innermost open level: segment, transport or request. *)
profStore[name_String, value_] := Which[
  profSOpen, profSNotes[name] = Append[Lookup[profSNotes, name, {}], value],
  profTOpen, profTNotes[name] = Append[Lookup[profTNotes, name, {}], value],
  True, profRNotes[name] = Append[Lookup[profRNotes, name, {}], value]];
SetAttributes[profNote, HoldRest];
profNote[name_String, expr_] := Module[{saved = profStage},
  profSwitch0["_probe", False];
  profStore[name, profJ[Quiet[expr]]];
  profSwitch0[saved, False]];
profTick[name_String] := Which[
  profSOpen, profAdd[profSTicks, name, 1],
  profTOpen, profAdd[profTTicks, name, 1],
  True, profAdd[profRTicks, name, 1]];

(* Size counts: monomials of an expanded expression; coefficient products that Expand[m.v] forms before
   the old code truncates the result (the number of multiplications of high-precision numbers). *)
profMonomials[e_] := If[Head[e] === Plus, Length[e], If[e === 0, 0, 1]];
profProducts[m_, v_] := Total[Table[profMonomials[m[[i, j]]] profMonomials[v[[j]]], {i, Length[m]}, {j, Length[v]}], 2];

profTable[wall_, cpu_] := Association[Table[k -> <|"wall_s" -> wall[k], "cpu_s" -> Lookup[cpu, k, 0]|>, {k, Keys[wall]}]];
profOwn[wall_] := Total[Values[KeySelect[wall, !StringStartsQ[#, "_"] &]]];

(* -------------------------------------------------------------------------------- segments, transports *)
profSegBegin[index_, of_] := (
  If[profSOpen, profSegEnd[]];
  profFlush[];
  profSOpen = True; profSW = <||>; profSC = <||>; profSNotes = <||>; profSTicks = <||>;
  profSInfo = <|"index" -> index, "of" -> of|>;);
profSegEnd[] := If[profSOpen,
  profFlush[];
  AppendTo[profSegs, Join[profSInfo, <|"wall_s" -> profOwn[profSW], "stages" -> profTable[profSW, profSC],
    "notes" -> profSNotes, "ticks" -> profSTicks|>]];
  profSOpen = False];

profTransportBegin[family_, crossing_] := (
  If[profTOpen, profTransportEnd[]];
  profFlush[];
  profTOpen = True; profTW = <||>; profTC = <||>; profTNotes = <||>; profTTicks = <||>; profSegs = {};
  profTInfo = <|"family" -> family,
    "crossing" -> If[IntegerQ[crossing], crossing, Count[profTransports, profX_ /; profX["family"] === family] + 1]|>;);
(* Reads the old code's p0 (start point), p1 (end point) and pli (segments of the contour). *)
profTransportEnd[] := Module[{saved, info},
  If[profSOpen, profSegEnd[]];
  saved = profStage;
  profSwitch0["_probe", False];
  info = Quiet[<|"from" -> If[ListQ[p0], N[p0], Null], "to" -> If[ListQ[p1], N[p1], Null],
    "on_grid" -> (p0 === p1), "n_segments" -> If[p0 === p1, 0, If[ListQ[pli], Length[pli], Null]]|>];
  profFlush[];
  If[profTOpen,
    AppendTo[profTransports, Join[profTInfo, info, <|"wall_s" -> profOwn[profTW], "cpu_s" -> profOwn[profTC],
      "stages" -> profTable[profTW, profTC], "notes" -> profTNotes, "ticks" -> profTTicks, "segments" -> profSegs|>]]];
  profTOpen = False; profSegs = {};
  profSwitch0["family_loop", False]];

(* ------------------------------------------------------------------------------------ requests, calls *)
profSettings[] := Quiet[<|"acc" -> If[NumericQ[acc], acc, Null], "MaxExtraPrecision" -> $MaxExtraPrecision,
  "MinPrecision" -> $MinPrecision, "MaxPrecision" -> $MaxPrecision, "MachinePrecision" -> N[$MachinePrecision],
  "precinput" -> If[NumericQ[precinput], precinput, Null]|>];

profInit[mode_String, channel_String] := (
  profMode = mode; profChannel = channel; profResetRequest[];
  profInitSession = SessionTime[]; profInitCpu = TimeUsed[];
  profStage = "_init"; profT = AbsoluteTime[]; profC = TimeUsed[];
  profSwitch0["_init", False];);

(* Persistent mode: the one-off loading is over; write it as the startup record. *)
profStartupDone[] := (
  profSwitch0["_idle", False];
  profAppend[<|"type" -> "startup", "mode" -> profMode, "channel" -> profChannel, "pid" -> $ProcessID,
    "version" -> $Version, "session_time_at_init_s" -> profInitSession, "cpu_at_init_s" -> profInitCpu,
    "session_time_s" -> SessionTime[], "cpu_s" -> TimeUsed[],
    "stages" -> profTable[profRW, profRC], "notes" -> profRNotes, "settings" -> profSettings[],
    "loadavg" -> Quiet[ToExpression /@ Take[StringSplit[ReadString["/proc/loadavg"]], 3]]|>];
  profResetRequest[];);

profBegin[request_] := (
  If[profTOpen, profTransportEnd[]];
  profSwitch0["_idle", False];
  profResetRequest[];
  profId = If[ListQ[request], First[request], request];
  profBeginSession = SessionTime[];
  profStage = "parse_inputs"; profT = AbsoluteTime[]; profC = TimeUsed[];);

(* The end of the old code's request body (or of the script, in system-call mode). *)
profEndMark[] := profSwitch0["_after", False];

profEnd[] := Module[{endSession},
  If[profSOpen, profSegEnd[]];
  If[profTOpen, profTransportEnd[]];
  If[profStage =!= "_after", profSwitch0["_after", False]];
  endSession = SessionTime[];
  profAppend[<|"type" -> "request", "mode" -> profMode, "channel" -> profChannel, "pid" -> $ProcessID,
    "id" -> profId, "status" -> If[StringQ[pphjStatus], pphjStatus, Null],
    "script_args" -> If[profMode === "syscall" && ListQ[$ScriptCommandLine], Rest[$ScriptCommandLine], Null],
    "session_time_at_init_s" -> If[profMode === "syscall", profInitSession, Null],
    "session_time_at_begin_s" -> If[profMode === "syscall", profInitSession, profBeginSession],
    "session_time_at_end_s" -> endSession,
    "own_wall_s" -> profOwn[profRW], "own_cpu_s" -> profOwn[profRC],
    "stages" -> profTable[profRW, profRC], "entries" -> profRN, "notes" -> profRNotes, "ticks" -> profRTicks,
    "transports" -> profTransports, "settings" -> profSettings[], "mem_in_use_bytes" -> MemoryInUse[],
    "loadavg" -> Quiet[ToExpression /@ Take[StringSplit[ReadString["/proc/loadavg"]], 3]]|>];
  profResetRequest[];
  profStage = "_idle"; profT = AbsoluteTime[]; profC = TimeUsed[];];

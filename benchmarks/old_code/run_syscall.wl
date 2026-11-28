(* pp_hj baseline, system-call mode: run ONE original old-code script, unchanged, for one phase-space point.

   This is the recipe of the user's email (one kernel start per boson and point), made runnable under the
   WolframKernel of this host. The shim changes nothing in the old code; it supplies:
     1. the one-thread runtime options (the host has 384 logical CPUs);
     2. $ScriptCommandLine, which the old scripts read their arguments from and which is empty when a
        kernel is started with -script on a loader file;
     3. measurement probes that run when the kernel exits ($Epilog): elapsed and CPU time of the script
        proper (without the kernel start-up), peak memory, and the text of the old code's error log entry.

   Environment:
     PPHJ_OLD_SCRIPT        absolute path of the original script (expew.wls or exphj1l.wls) in the run tree
     PPHJ_OLD_ARGS          JSON list of strings: the script arguments (s t mH mV outfile, or s t mH mT)
     PPHJ_OLD_META          optional: file that receives the probes as "key value" lines
     PPHJ_OLD_HASH_VERSION  optional: $Version the run tree's grid view was keyed for; the kernel refuses
                            to run with another version, because the file names would not match. *)
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1, "MKLThreadNumber" -> 1}];
pphjBoot = SessionTime[];
pphjW0 = AbsoluteTime[];
pphjC0 = TimeUsed[];
pphjScript = Environment["PPHJ_OLD_SCRIPT"];
pphjArgs = StringCases[Environment["PPHJ_OLD_ARGS"], "\"" ~~ Shortest[x___] ~~ "\"" :> x];
pphjMeta = Environment["PPHJ_OLD_META"];
If[!StringQ[pphjScript] || !FileExistsQ[pphjScript],
  Print["PPHJ SHIM: PPHJ_OLD_SCRIPT does not name a file"]; Exit[2]];
If[StringQ[Environment["PPHJ_OLD_HASH_VERSION"]] && Environment["PPHJ_OLD_HASH_VERSION"] =!= $Version,
  Print["PPHJ SHIM: the run tree was keyed for ", Environment["PPHJ_OLD_HASH_VERSION"],
    " but this kernel is ", $Version, "; rebuild it with setup_runtree.py"]; Exit[3]];

(* Probe: remember what the old code appends to its error log (the reason of an abort). The entry is
   written exactly as before. *)
pphjError = "";
Unprotect[PutAppend];
PutAppend[pphjE_, pphjF_String] /; (!TrueQ[pphjInPut] && StringEndsQ[pphjF, "err_log.txt"]) :=
  Block[{pphjInPut = True}, pphjError = ToString[pphjE, InputForm]; PutAppend[pphjE, pphjF]];
Protect[PutAppend];

pphjNumber[x_] := ToString[CForm[N[x]]];
$Epilog := If[StringQ[pphjMeta],
  Module[{stream = OpenWrite[pphjMeta], status},
    status = Quiet[ReadString["/proc/" <> ToString[$ProcessID] <> "/status"]];
    WriteString[stream,
      "version ", $Version, "\n",
      "boot_s ", pphjNumber[pphjBoot], "\n",
      "script_wall_s ", pphjNumber[AbsoluteTime[] - pphjW0], "\n",
      "script_cpu_s ", pphjNumber[TimeUsed[] - pphjC0], "\n",
      "max_memory_bytes ", ToString[MaxMemoryUsed[]], "\n",
      "vm_hwm_kb ", If[StringQ[status],
        First[StringCases[status, "VmHWM:" ~~ Whitespace ~~ d : DigitCharacter .. :> d], "0"], "0"], "\n",
      "error ", StringTake[StringReplace[pphjError, "\n" -> " "], UpTo[600]], "\n"];
    Close[stream]]];

Block[{$ScriptCommandLine = Prepend[pphjArgs, pphjScript]}, Get[pphjScript]];
Exit[0];

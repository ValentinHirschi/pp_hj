#!/usr/bin/env python3
"""Stage-by-stage profile of the old code (see PROFILE.md in this directory).

Subcommands:

  setup   build a separate, instrumented run tree: copies of the scripts of the baseline run tree with calls of
          the stage timers of profile_stages.wl inserted (and nothing else changed: every copy is checked to
          differ from its source by insertions only), a private view of the boundary grids (links to the same
          files as the baseline view), and a copy of the one-loop grid;
  sample  choose the profiled points of benchmarks/points/mc200.json: three per stratum, at the middle of
          each third of the stratum's cost distribution in the reference, plus cheap warm-up points that
          absorb the one-off autoloading of the first request of every kernel;
  run     run the sample through run_benchmark.py (unchanged) on the instrumented tree, optionally together
          with an uninstrumented control run on the baseline run tree at the same time;
  reduce  join the stage records with the results, check the printed digits against benchmarks/reference,
          compare the times with the control run and the reference, and write the stage tables
          (old_profile.json, and a Markdown rendering).

Only the Python standard library is used. Source SCRATCHPAD/ops/env.sh first (WOLFRAM_KERNEL, WOLFRAMINIT).
The stage timers profile_stages.wl are kept with the other Wolfram drivers outside this Mathematica-free
repository: PP_HJ_OLD_CODE_DRIVERS names their directory (see README.md).
"""

import argparse
import difflib
import hashlib
import json
import os
import pathlib
import re
import shutil
import statistics
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
BENCH = HERE.parent
WS = pathlib.Path(os.environ.get("PP_HJ_WORKSPACE", pathlib.Path(__file__).resolve().parents[3]))
BASE_TREE = WS / "SCRATCHPAD/work/baseline/runtree"
BASE_LOCKS = WS / "SCRATCHPAD/work/baseline/runs/cpu_locks"
OUT_DEFAULT = WS / "SCRATCHPAD/work/speedup/old"
PAUSE = WS / "SCRATCHPAD/ops/PAUSE"
# The Wolfram-language drivers that run the old code (run_syscall.wl, run_persistent.wl, persist_common.wl,
# profile_stages.wl) are kept outside this Mathematica-free repository. Set PP_HJ_OLD_CODE_DRIVERS to their
# directory; the default is SCRATCHPAD/oracle_tools/old_code in the workspace.
DRIVERS = pathlib.Path(os.environ.get("PP_HJ_OLD_CODE_DRIVERS", WS / "SCRATCHPAD/oracle_tools/old_code"))


def driver(name):
    """The path of the Wolfram driver `name` (kept outside the repository, see DRIVERS)."""
    path = DRIVERS / name
    if not path.is_file():
        raise SystemExit(f"the Wolfram driver {name} is not in {DRIVERS}: the drivers that run the old code are kept "
                         "outside this repository; set PP_HJ_OLD_CODE_DRIVERS to their directory")
    return path
PROFILE_WL = "@PROFILE_WL@"

# ----------------------------------------------------------------------------------------------- insertions
# Each entry: (anchor, "before" | "after", inserted text). The anchor must occur exactly once in the source
# file; the text is inserted immediately before or after it. Stage names are explained in PROFILE.md.


def head(mode, channel):
    return f'Get["{PROFILE_WL}"];\nprofInit["{mode}","{channel}"];\n'


INSERTIONS = {
    # ---------------------------------------------------------------- two-loop engine (both modes)
    "ew/ExpCan4_Reg.wl": [
        ("SetGlobalV[]:=Module[{},\n", "after", 'profSwitch["read_boundary"];\n'),
        ("Table[signimV[vv[ii]]=Sign[Coefficient[Association[cov][vv[ii]],x]],{ii,nvar}];", "before",
         'profSwitch["contour_setup"];\n'),
        ('print["Finding DEFactors "];\n', "after", 'profSwitch["singularities"];\n'),
        ("tab=Last/@(Table[$i=ii;NSolve[{arglifull[[ii]]==0&&-2<Re[x]<3},x,WorkingPrecision->prec+100],"
         "{ii,Length@arglifull}]//Flatten);\n", "after",
         'profNote["n_letters",Length[arglifull]];profNote["singularity_working_precision",prec+100];'
         'profNote["n_singular_points",Length[tab]];\n'),
        ("singli0=(tmp=(Cases[singli,a_/;-2<a<0]//Sort);", "before", 'profSwitch["segmentation"];\n'),
        ('print["checking end-point"];', "before", 'profNote["n_segments",Length[pli]];profSwitch["contour_checks"];\n'),
        ("result=Table[\nprec;\n", "after", 'profSegBegin[nn,Length[pli]];profSwitch["segment_setup"];\n'),
        ("atildex=DEcov[atilde/.repabove,cov];", "before", 'profSwitch["de_on_contour"];\n'),
        ('print["Finding sign x "];', "before", 'profSwitch["root_branch_series"];\n'),
        ("prec=- 10 Log[10,$PrecTarget $Offset];\n", "after",
         'profNote["root_series_order",prec];profNote["root_series_digits",prec+acc];'
         'profNote["n_roots",Length[rli]];profNote["n_logs",Length[logli]];\n'),
        ('prec=$PrecStart;\nprint["Finding trunc ord..."];', "before", 'profSwitch["dlog_setup"];\n'),
        ("Label[IncrTrOrd];\n", "after", 'profTick["passes"];profSwitch["truncation_order_search"];\n'),
        ("prec=prec+$Increment;\n", "after", 'profTick["truncation_iterations"];\n'),
        ('print["expanding dlogs "];', "before",
         'profNote["truncation_order",prec];profNote["series_digits",acc+prec];profSwitch["dlog_series"];\n'),
        ('print["set extra trunc ord"];', "before", 'profSwitch["de_checks"];\n'),
        ('print["Expanding..."];', "before",
         'profNote["dimension",Length[dxse]];profNote["de_nonzero_entries",Count[Flatten[dxse],Except[0]]];'
         'profNote["de_monomials",Total[If[Head[#]===Plus,Length[#],If[#===0,0,1]]&/@Flatten[dxse]]];'
         'profNote["de_precision",Precision[dxse]];profNote["extra_truncation",extratrunc];'
         'profNote["bc_working_precision",2 acc];profSwitch["boundary_prepare"];\n'),
        ("solm1=out[nn-1];", "before", 'profNote["boundary_accuracy",Accuracy[out[0]]];\n'),
        ('print["started integrating order eps", oo];\n', "after", 'profSwitch["eps_integration"];\n'),
        ("solordp[oo]=intexp[Expand[dxse.solord[oo-1]],x,prec]//Expand;\n", "before",
         'profNote["series_products",profProducts[dxse,solord[oo-1]]];\n'),
        ("solordp[oo]=intexp[Expand[dxse.solord[oo-1]],x,prec]//Expand;\n", "after",
         'profNote["solution_monomials",Total[profMonomials/@solordp[oo]]];\n'),
        ('print["fixing bc"];', "before", 'profSwitch["bc_equations"];\n'),
        ("solordc[oo]=NSolve[", "before", 'profSwitch["bc_solve"];\n'),
        ('print["done"];', "before", 'profSwitch["bc_apply"];\n'),
        ("solresc=Table[solord[oo],{oo,0,ordeps}];", "before", 'profSwitch["solution_assembly"];\n'),
        ("errli[nn]=esterr[out[nn],nn,ordeps+1,extratrunc,prec];", "before", 'profSwitch["error_estimate"];\n'),
        ("CheckSmallDenCan[solresc,xli,extratrunc];", "before",
         'profNote["segment_error",errli[nn]];profNote["solution_accuracy",Accuracy[solresc]];'
         'profNote["solution_precision",Precision[solresc]];profSwitch["consistency_checks"];\n'),
        ("If[!FreeQ[solresc,Log]&&(signim==0||AbsentThrQ===0)&&(!singbc),CheckSpuriousLogs", "before",
         'profSwitch["spurious_log_check"];\n'),
        ("If[VanishingSRQ===0 &&", "before", 'profSwitch["sqrt_cut_check"];\n'),
        ("out[nn]\n\n,{nn,Length@pli}]//AbsoluteTiming;", "before", 'profSegEnd[];profSwitch["transport_finish"];\n'),
    ],
    # ---------------------------------------------------------------- two-loop, persistent mode
    "ew/expew_persistent.wls": [
        ('Get["ExpCan4_Reg.wl"];\n', "before", head("persistent", "ew") + 'profSwitch["load_package"];\n'),
        ('Get["ExpCan4_Reg.wl"];\n', "after", 'profSwitch["script_definitions"];\n'),
        ("$PreloadQ=(pphjPreloadBosons=!={});", "before", 'profSwitch["preload_static_data"];\n'),
        ('Get["FFlist.mx"];\n$LoadOnlyQ=False;', "before", 'profSwitch["load_ff_expressions"];\n'),
        ("pphjStartup[];", "before", "profStartupDone[];\n"),
        ("pphjBegin[pphjRequests[[pphjI]]];\n", "after", "profBegin[pphjRequests[[pphjI]]];\n"),
        ('pphjMark["transports_done"];', "before", 'profSwitch["load_ff_expressions"];\n'),
        ("Do[INTP[p1li[[ii]]]", "before", 'profSwitch["read_masters"];\n'),
        ("pinN=#[[1]]->N[#[[2]],acc]&/@pin;", "before", 'profSwitch["projection"];\n'),
        ("(*--------delete files----------*)", "before", 'profSwitch["delete_temp_files"];\n'),
        ('print["Points evaluated ",p1li//N];', "before", 'profSwitch["output"];\n'),
        (",pphjTimeLimit,pphjTimedOut[]],pphjAborted[]]];", "before", "profEndMark[];\n"),
        ("pphjEnd[pphjPeak];\n", "after", "profEnd[];\n"),
    ],
    "ew/expewmi_persistent.m": [
        ('SetDirectory[basedir<>"/"<>FileTag];', "before", 'profSwitch["load_de_matrices"];\n'),
        ("RegionLabel=$Mass;", "before", 'profSwitch["load_grid_index"];\n'),
        ("pphjT0=AbsoluteTime[];\n", "after", 'profTransportBegin[FileTag,iip1];\nprofSwitch["start_point_search"];\n'),
        ("If[saveQ,SaveResRegion[]];", "before", 'profSwitch["save_boundary"];\n'),
        ("Label[skip];\n", "after", "profTransportEnd[];\n"),
    ],
    # ---------------------------------------------------------------- two-loop, system-call mode (originals)
    "ew/expew.wls": [
        ("If[ByteCount[$mypath]==0,", "before", head("syscall", "ew") + 'profSwitch["script_head"];\n'),
        ('Get["ExpCan4_Reg.wl"];\n', "before", 'profSwitch["load_package"];\n'),
        ('Get["ExpCan4_Reg.wl"];\n', "after", 'profSwitch["parse_inputs"];\n'),
        ('print["loading FF ",Date[]];', "before", 'profSwitch["load_ff_expressions"];\n'),
        ("Do[INTP[p1li[[ii]]]", "before", 'profSwitch["read_masters"];\n'),
        ("pinN=#[[1]]->N[#[[2]],acc]&/@pin;", "before", 'profSwitch["projection"];\n'),
        ("(*--------delete files----------*)", "before", 'profSwitch["delete_temp_files"];\n'),
        ('print["Points evaluated ",p1li//N]', "before", 'profSwitch["output"];\n'),
        ("Exit[];", "before", "profEndMark[];profEnd[];\n"),
    ],
    "ew/expewmi.m": [
        ('SetDirectory[basedir<>"/"<>FileTag];', "before", 'profSwitch["load_de_matrices"];\n'),
        ("RegionLabel=$Mass;", "before", 'profSwitch["load_grid_index"];\n'),
        ('WriteLine[outFilename,FileTag<>", point "<>ToString[iip1]];', "before",
         'profTransportBegin[FileTag,iip1];\nprofSwitch["start_point_search"];\n'),
        ("If[saveQ,SaveResRegion[]];", "before", 'profSwitch["save_boundary"];\n'),
        ("Label[skip];\n", "after", "profTransportEnd[];\n"),
    ],
    # ---------------------------------------------------------------- one-loop engine (both modes)
    "hj1l/ExpCan3_Resc.m": [
        ("SetGlobalV[]:=Module[{},\n", "after", 'profSwitch["read_boundary"];\n'),
        ('print["end-point and overlapping singularities", Date[]];', "before", 'profSwitch["contour_checks"];\n'),
        ("Table[signimV[vv[ii]]=Sign[Coefficient[Association[cov][vv[ii]],x]],{ii,nvar}];", "before",
         'profSwitch["contour_setup"];\n'),
        ('print["Finding DEFactors ",Date[]];\n', "after", 'profSwitch["singularities"];\n'),
        ("tab=Last/@(Table[$i=ii;NSolve[{arglifull[[ii]]==0,Abs[x]<3},x,WorkingPrecision->prec+100],"
         "{ii,Length@arglifull}]//Flatten);\n", "after",
         'profNote["n_letters",Length[arglifull]];profNote["singularity_working_precision",prec+100];'
         'profNote["n_singular_points",Length[tab]];\n'),
        ('print["segmentation ",Date[]];', "before", 'profSwitch["segmentation"];\n'),
        ('print["checking segments", Date[]];', "before", 'profNote["n_segments",Length[pli]];profSwitch["contour_checks"];\n'),
        ("result=Table[\nprec;\n", "after", 'profSegBegin[nn,Length[pli]];profSwitch["segment_setup"];\n'),
        ("atildex=DEcov[atilde/.repabove,cov];", "before", 'profSwitch["de_on_contour"];\n'),
        ('print["Finding sign x ",Date[]];', "before", 'profSwitch["root_branch_series"];\n'),
        ("prec=- 10 Log[10,$PrecTarget $Offset];\n", "after",
         'profNote["root_series_order",prec];profNote["root_series_digits",prec+acc];'
         'profNote["n_roots",Length[rli]];profNote["n_logs",Length[logli]];\n'),
        ('prec=$PrecStart;\nprint["Finding trunc ord...",Date[]];', "before", 'profSwitch["dlog_setup"];\n'),
        ("Label[IncrTrOrd];\n", "after", 'profTick["passes"];profSwitch["truncation_order_search"];\n'),
        ("prec=prec+10;\n", "after", 'profTick["truncation_iterations"];\n'),
        ('print["truncation ",prec];', "before",
         'profNote["truncation_order",prec];profNote["series_digits",acc+prec];profSwitch["de_series_assembly"];\n'),
        ("out[0]=Transpose[boundary0][[;;]]//Transpose;", "before",
         'profNote["dimension",Length[dxse]];profNote["de_nonzero_entries",Count[Flatten[dxse],Except[0]]];'
         'profNote["de_monomials",Total[If[Head[#]===Plus,Length[#],If[#===0,0,1]]&/@Flatten[dxse]]];'
         'profNote["de_precision",Precision[dxse]];profSwitch["boundary_prepare"];\n'),
        ("solord[0]=chopp[SetPrecision[out[0][[1]],prec+acc],prec];\n", "after",
         'profNote["boundary_precision",Precision[solord[0]]];\n'),
        ('print["started integrating order eps", oo];\n', "after", 'profSwitch["eps_integration"];\n'),
        ("solordp[oo]=intexp[Expand[dxse.solord[oo-1]],x,prec]//Expand;\n", "before",
         'profNote["series_products",profProducts[dxse,solord[oo-1]]];\n'),
        ("solordp[oo]=intexp[Expand[dxse.solord[oo-1]],x,prec]//Expand;\n", "after",
         'profNote["solution_monomials",Total[profMonomials/@solordp[oo]]];\n'),
        ("solordc[oo]=Solve[", "before", 'profSwitch["bc_solve"];\n'),
        ("If[!FreeQ[solordc[oo],log0],", "before", 'profSwitch["bc_apply"];\n'),
        ("solresc=Table[solord[oo],{oo,0,ordeps}];", "before", 'profSwitch["solution_assembly"];\n'),
        ("If[!FreeQ[solresc,Log]&&signim==0,", "before",
         'profNote["solution_accuracy",Accuracy[solresc]];profNote["solution_precision",Precision[solresc]];'
         'profSwitch["spurious_log_check"];\n'),
        ("If[!FreeQ[solresc,a_^r_Rational]&&signim==0,", "before", 'profSwitch["sqrt_cut_check"];\n'),
        ("out[nn]=solresc/.x->signx /rad (x-x0)", "before", 'profSwitch["solution_assembly"];\n'),
        ("errli[nn]=esterr[out[nn],nn,ordeps+1];", "before", 'profSwitch["error_estimate"];\n'),
        ("out[nn]\n\n,{nn,Length@pli}]//AbsoluteTiming;", "before",
         'profNote["segment_error",errli[nn]];profSegEnd[];profSwitch["transport_finish"];\n'),
        ("bclist=DeleteCases[bclist,a_/;Union[NumericQ/@(a)]=!={True},1];\n", "after",
         'profNote["grid_points",Length[bclist]];\n'),
        ("If[posreg=!={},bclist=bclist[[posreg]]];\n", "after", 'profNote["grid_points_same_region",Length[bclist]];\n'),
    ],
    # ---------------------------------------------------------------- one-loop, persistent mode
    "hj1l/exphj1l_persistent.wls": [
        ('Get[$myImportPath<>"/ExpCan3_Resc.m"];\n', "before", head("persistent", "top") + 'profSwitch["load_package"];\n'),
        ('Get[$myImportPath<>"/ExpCan3_Resc.m"];\n', "after", 'profSwitch["script_definitions"];\n'),
        ("$PreloadQ=(pphjPreloadBosons=!={});", "before", 'profSwitch["preload_static_data"];\n'),
        ('fflist=Get["FFlist_HJ1L.txt"];\n$LoadOnlyQ=False;', "before", 'profSwitch["load_ff_expressions"];\n'),
        ("pphjStartup[];", "before", "profStartupDone[];\n"),
        ("pphjBegin[pphjRequests[[pphjI]]];\n", "after", "profBegin[pphjRequests[[pphjI]]];\n"),
        ('pphjMark["transports_done"];', "before", 'profSwitch["load_ff_expressions"];\n'),
        ("Do[INTP[p1li[[ii]]]", "before", 'profSwitch["read_masters"];\n'),
        ("fflistn=fflist*loopMeasure", "before", 'profSwitch["projection"];\n'),
        ('pphjMark["ff_done"];', "before", 'profSwitch["output"];\n'),
        (",pphjTimeLimit,pphjTimedOut[]],pphjAborted[]]];", "before", "profEndMark[];\n"),
        ("pphjEnd[pphjPeak];\n", "after", "profEnd[];\n"),
    ],
    "hj1l/HJ1L/HJ1L_persistent.m": [
        ('FileTag="HJ1L";', "before", 'profSwitch["load_de_matrices"];\n'),
        ("pphjT0=AbsoluteTime[];\n", "after", 'profTransportBegin[FileTag,Automatic];\nprofSwitch["grid_index_read"];\n'),
        ("Setp0[];", "before", 'profSwitch["start_point"];\n'),
        ("SaveRes[];", "before", 'profSwitch["save_boundary"];\n'),
        ("Label[skip];\n", "after", "profTransportEnd[];\n"),
    ],
    # ---------------------------------------------------------------- one-loop, system-call mode (originals)
    "hj1l/exphj1l.wls": [
        ("If[ByteCount[$mypath]==0,", "before", head("syscall", "top") + 'profSwitch["script_head"];\n'),
        ('Get[$myImportPath<>"/ExpCan3_Resc.m"];\n', "before", 'profSwitch["load_package"];\n'),
        ('Get[$myImportPath<>"/ExpCan3_Resc.m"];\n', "after", 'profSwitch["parse_inputs"];\n'),
        ('print["loading FF ",Date[]];', "before", 'profSwitch["load_ff_expressions"];\n'),
        ("Do[INTP[p1li[[ii]]]", "before", 'profSwitch["read_masters"];\n'),
        ("fflistn=fflist*loopMeasure", "before", 'profSwitch["projection"];\n'),
        ('Print["points evaluated: ", p1li//N]', "before", 'profSwitch["output"];\n'),
        ('Print["END_OUTPUT_STREAM"];\n', "after", "profEndMark[];profEnd[];\n"),
    ],
    "hj1l/HJ1L/HJ1L.m": [
        ('FileTag="HJ1L";', "before", 'profSwitch["load_de_matrices"];\n'),
        ("ImportBC[];", "before", 'profTransportBegin[FileTag,Automatic];\nprofSwitch["grid_index_read"];\n'),
        ("Setp0[];", "before", 'profSwitch["start_point"];\n'),
        ("SaveRes[];", "before", 'profSwitch["save_boundary"];\n'),
        ("Label[skip];\n", "after", "profTransportEnd[];\n"),
    ],
}

# What each stage is, in the old code (PROFILE.md repeats this with file names).
STAGES = {
    "parse_inputs": "rationalise s, t, mH, mV; snap the mass ratio; physicality check; the four crossings",
    "load_package": "Get of the engine package (ExpCan4_Reg.wl / ExpCan3_Resc.m: definitions and the symbolic "
                    "table of primitives of Log^n x^m)",
    "script_head": "start of the original script: working directory, output file header",
    "script_definitions": "definitions and constants of the request loop script",
    "preload_static_data": "persistent start-up: entry of the one-off loading",
    "load_de_matrices": "per family: DE matrix atilde, pre-canonical functions, letter lists (DEFactors, "
                        "DEFactorsRat via RationalDen, AlgebraicArguments); a cache lookup when preloaded",
    "load_grid_index": "two-loop, per family: import and parse the index of grid points of the boson "
                       "(ImportBCRegion, ~16300 lines); a cache lookup when preloaded",
    "load_ff_expressions": "form-factor expressions (FFlist.mx / FFlist_HJ1L.txt); a check when preloaded",
    "start_point_search": "two-loop Setp0: keep grid points in the sign region of the end point, Nearest",
    "grid_index_read": "one-loop ImportBC: read and parse the (growing) index file, sign filter, Nearest[.., 10]",
    "start_point": "one-loop Setp0: take the nearest grid point, hash it",
    "read_boundary": "SetGlobalV: straight-line contour p0 -> p1 and three Gets of the start point's boundary file",
    "contour_setup": "SetGlobalV: signs of i0 per variable, square-root replacement tables",
    "singularities": "FindExpSegments: NSolve for the zeros of every letter on the contour (high precision)",
    "segmentation": "FindExpSegments: expansion points and radii (segments) from the singularities",
    "contour_checks": "CheckEndPSing, CheckSegments, IntersectionSpuriousPhysicalQ (Solve, Simplify, RationalDen)",
    "segment_setup": "per segment: centre, boundary point, radius, branch replacements above thresholds",
    "de_on_contour": "per segment: substitute the contour into the DE matrix (DEcov) and Expand",
    "root_branch_series": "per segment: Series of the square-root letters (order 200/220 at 300/420 digits) "
                          "to fix the sign of the expansion variable",
    "dlog_setup": "per segment: rescaled logs, their derivatives, 1/letters on the segment",
    "truncation_order_search": "per segment: While loop raising the series order until the expanded letters "
                               "(two-loop: 1/letters; one-loop: dlogs) match at the segment ends to 1e-20/1e-22",
    "dlog_series": "two-loop, per segment: Series of the dlogs at the final order, assembly of the expanded DE",
    "de_series_assembly": "one-loop, per segment: assembly of the expanded DE, SetPrecision, chop",
    "de_checks": "two-loop, per segment: negative powers, variable list of the expanded DE",
    "boundary_prepare": "per segment: accuracy checks and SetAccuracy/SetPrecision of the boundary values",
    "eps_integration": "per segment and eps order: primitive of dxse.solution (Expand, chop, rule-based "
                       "integration with the table of primitives)",
    "bc_equations": "two-loop, per segment and eps order: matching equations at the segment's boundary point",
    "bc_solve": "per segment and eps order: NSolve (two-loop, WorkingPrecision 2 acc) / Solve (one-loop) for the "
                "integration constants",
    "bc_apply": "per segment and eps order: accuracy checks, SetAccuracy, Rationalize of the constants, substitution",
    "solution_assembly": "per segment: collect the eps orders; rescale the series back to the contour variable",
    "error_estimate": "per segment: esterr (truncation error from the dropped highest powers)",
    "consistency_checks": "two-loop, per segment: small denominators, absent thresholds, vanishing roots",
    "spurious_log_check": "per segment: coefficients of spurious logarithms (CheckSpuriousLogs)",
    "sqrt_cut_check": "per segment: square-root cuts of the pre-canonical functions (CheckSpuriousSR, Series)",
    "transport_finish": "per transport: error sum and checks after the last segment",
    "save_boundary": "SaveExpm(Region): evaluate the series at the end point, Put the boundary file "
                     "(one-loop: and append the point to the grid index)",
    "family_loop": "between transports and families",
    "read_masters": "Get of the eight (one-loop: four) boundary files just written",
    "projection": "substitute the masters into the form-factor expressions, Rationalize",
    "delete_temp_files": "two-loop: delete the eight temporary boundary files",
    "output": "format the eight numbers; two-loop: write the result file through an external python3 process",
}

GROUPS = {
    "start point and boundary file": ["start_point_search", "grid_index_read", "start_point", "read_boundary"],
    "singularities and segments of the contour": ["contour_setup", "singularities", "segmentation", "contour_checks"],
    "expansion of the DE on each segment": ["segment_setup", "de_on_contour", "root_branch_series", "dlog_setup",
                                            "truncation_order_search", "dlog_series", "de_series_assembly", "de_checks"],
    "integration order by order in eps": ["eps_integration", "solution_assembly"],
    "matching at the segment boundaries": ["boundary_prepare", "bc_equations", "bc_solve", "bc_apply"],
    "error estimate and consistency checks": ["error_estimate", "consistency_checks", "spurious_log_check",
                                              "sqrt_cut_check", "transport_finish"],
    "writing the boundary values": ["save_boundary"],
    "masters, projection, output": ["read_masters", "projection", "delete_temp_files", "output", "load_ff_expressions"],
    "inputs and per-family setup": ["parse_inputs", "load_de_matrices", "load_grid_index", "family_loop",
                                    "script_head", "script_definitions", "load_package", "preload_static_data"],
}
STAGE_GROUP = {stage: group for group, stages in GROUPS.items() for stage in stages}


# --------------------------------------------------------------------------------------------------- setup
def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def instrument(text, insertions, label):
    """Apply the insertions to `text`; every anchor must occur exactly once. Returns the new text."""
    points = []
    for anchor, where, inserted in insertions:
        count = text.count(anchor)
        if count != 1:
            raise SystemExit(f"{label}: anchor occurs {count} times: {anchor!r}")
        offset = text.index(anchor) + (len(anchor) if where == "after" else 0)
        points.append((offset, len(points), inserted))
    points.sort()
    pieces, last = [], 0
    for offset, _, inserted in points:
        pieces.append(text[last:offset])
        pieces.append(inserted)
        last = offset
    pieces.append(text[last:])
    new = "".join(pieces)
    # Independent check: the copy differs from its source by insertions only.
    matcher = difflib.SequenceMatcher(None, text, new, autojunk=False)
    kinds = {tag for tag, *_ in matcher.get_opcodes()}
    if not kinds <= {"equal", "insert"}:
        raise SystemExit(f"{label}: the instrumented copy is not a pure insertion ({kinds})")
    if sum(j2 - j1 for tag, i1, i2, j1, j2 in matcher.get_opcodes() if tag == "insert") != len(new) - len(text):
        raise SystemExit(f"{label}: insertion bookkeeping does not add up")
    return new


def link_view(source_dir, target_dir):
    """A private BClist directory: links with the same names and targets as the baseline view's links."""
    if target_dir.exists():
        shutil.rmtree(target_dir)
    target_dir.mkdir(parents=True)
    count = 0
    with os.scandir(source_dir) as entries:
        for entry in entries:
            if entry.is_symlink():
                os.symlink(os.readlink(entry.path), target_dir / entry.name)
                count += 1
    return count


def cmd_setup(args):
    base, tree = args.base.resolve(), args.tree.resolve()
    if tree == base:
        raise SystemExit("the instrumented tree must not be the baseline run tree")
    tree.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((base / "manifest.json").read_text())
    profile_wl = tree / "profile_stages.wl"
    shutil.copyfile(driver("profile_stages.wl"), profile_wl)
    record = {"baseline_runtree": str(base), "hash_version": manifest["hash_version"], "created": time.strftime(
        "%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "profile_stages_wl_sha256": sha256(profile_wl), "files": {}}

    # Two-loop part: scripts, form-factor expressions, per family the DE data, index files and a link view.
    ew, base_ew = tree / "ew", base / "ew"
    ew.mkdir(exist_ok=True)
    for name in ("FFlist.mx",):
        shutil.copyfile(base_ew / name, ew / name)
    for family in ("Planar_EW1", "NP_EW1"):
        (ew / family / "Exists").mkdir(parents=True, exist_ok=True)
        for name in (f"atilde_{family}.txt", f"preCan_functions_{family}.txt"):
            shutil.copyfile(base_ew / family / name, ew / family / name)
        for path in sorted((base_ew / family / "Exists").iterdir()):
            shutil.copyfile(path, ew / family / "Exists" / path.name)
        links = link_view(base_ew / family / "BClist", ew / family / "BClist")
        record[f"links_{family}"] = links
        print(f"{family}: {links} links")
    # One-loop part: a full copy (small); run_benchmark.py gives every worker its own copy of it.
    hj, base_hj = tree / "hj1l", base / "hj1l"
    if hj.exists():
        shutil.rmtree(hj)
    shutil.copytree(base_hj, hj, ignore=shutil.ignore_patterns("*.diff", "err_log.txt", "*_log.txt"))

    for rel, insertions in INSERTIONS.items():
        source = base / rel
        text = source.read_text()
        filled = [(anchor, where, inserted.replace(PROFILE_WL, str(profile_wl))) for anchor, where, inserted in insertions]
        new = instrument(text, filled, rel)
        target = tree / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(new)
        diff = "".join(difflib.unified_diff(text.splitlines(True), new.splitlines(True),
                                            f"{rel} (baseline run tree)", f"{rel} (instrumented)"))
        pathlib.Path(str(target) + ".profile.diff").write_text(diff)
        record["files"][rel] = {"source_sha256": sha256(source), "instrumented_sha256": sha256(target),
                                "insertions": len(insertions)}
        print(f"{rel}: {len(insertions)} insertions")
    (tree / "manifest.json").write_text(json.dumps(dict(manifest, profile=record), indent=1) + "\n")
    print(f"instrumented run tree: {tree}")


# -------------------------------------------------------------------------------------------------- sample
def load(path):
    return json.loads(pathlib.Path(path).read_text())


def ok_cpu(entry):
    if not entry or entry.get("status") != "ok":
        return None
    return entry["user_s"] + entry["sys_s"]


def cmd_sample(args):
    reference = load(args.reference)
    by_stratum = {}
    for result in reference["results"]:
        w, z = ok_cpu(result["W"].get("persistent")), ok_cpu(result["Z"].get("persistent"))
        if w is None or z is None:
            continue
        by_stratum.setdefault(result["stratum"], []).append((w + z, result["id"]))
    sample, chosen = {}, set()
    for stratum, items in sorted(by_stratum.items()):
        items.sort()
        picks = []
        for quantile in (1 / 6, 3 / 6, 5 / 6):
            index = round(quantile * (len(items) - 1))
            picks.append(items[index][1])
        sample[stratum] = picks
        chosen.update(picks)
    bulk = sorted(item for item in by_stratum["bulk"] if item[1] not in chosen)
    warm_ew = [name for _, name in bulk[:8]]
    tops = sorted((ok_cpu(r["top"].get("persistent")), r["id"]) for r in reference["results"]
                  if r["id"] not in chosen and ok_cpu(r["top"].get("persistent")) is not None)
    warm_top = [name for _, name in tops[:8]]
    document = {
        "method": "per stratum of mc200: the points at the 1/6, 1/2 and 5/6 quantiles of the reference persistent "
                  "W+Z CPU time (the middles of the three thirds of the stratum's cost distribution); warm-up points "
                  "(the cheapest remaining points: bulk for W, Z; any stratum for top) are the first request of "
                  "every kernel and are left out of the statistics",
        "sample": sample,
        "warmup_ew": warm_ew,
        "warmup_top": warm_top,
    }
    pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.out).write_text(json.dumps(document, indent=1) + "\n")
    print(json.dumps(document, indent=1))


# ----------------------------------------------------------------------------------------------------- run
def check_pause():
    if PAUSE.exists():
        raise SystemExit(f"{PAUSE} exists: stopping before the next run")


def cmd_run(args):
    sample = load(args.sample)
    ids = [name for stratum in sorted(sample["sample"]) for name in sample["sample"][stratum]]
    if args.ids:
        ids = args.ids.split(",")
    work = args.out.resolve() / "runs"
    work.mkdir(parents=True, exist_ok=True)
    locks = work / "cpu_locks"
    if not locks.exists() and BASE_LOCKS.exists():
        locks.symlink_to(BASE_LOCKS)  # share the CPU reservations with every baseline run
    runner = [sys.executable, str(HERE / "run_benchmark.py"), "--points", str(BENCH / "points" / "mc200.json"),
              "--work", str(work), "--mode", args.mode]
    top = args.channels == "top"
    warm = [] if args.mode == "syscall" else (sample["warmup_top"] if top else sample["warmup_ew"])[: args.workers]
    common = ["--channels", args.channels, "--workers", str(args.workers), "--ids", ",".join(warm + ids)]
    if top and args.mode == "persistent":
        common.append("--clear-cache")  # as the one-loop persistent reference (README.md)
    commands = [runner + common + ["--runtree", str(args.tree.resolve()), "--name", args.name]]
    if args.control:
        commands.append(runner + common + ["--runtree", str(args.base.resolve()), "--name", args.control])
    check_pause()
    with open(work / "commands.txt", "a") as handle:
        for command in commands:
            handle.write(time.strftime("%Y-%m-%dT%H:%M:%SZ ", time.gmtime()) + " ".join(command) + "\n")
    processes = [subprocess.Popen(command) for command in commands]
    codes = [process.wait() for process in processes]
    if any(codes):
        raise SystemExit(f"run_benchmark.py exit codes {codes}")


# -------------------------------------------------------------------------------------------------- reduce
def read_jsonl(path):
    records = []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.strip():
            records.append(json.loads(line))
    return records


def run_records(run_dir):
    records = read_jsonl(run_dir / "results.jsonl")
    header = next(r for r in records if r["type"] == "run")
    evals = [r for r in records if r["type"] == "eval"]
    kernels = [r for r in records if r["type"] == "kernel"]
    end = next((r for r in records if r["type"] == "end"), None)
    return header, evals, kernels, end


def stage_records(run_dir, mode):
    """{tag: request record}, [startup records] from the profiler's files of a run."""
    requests, startups = {}, []
    if mode == "persistent":
        files = sorted((run_dir / "kernels").glob("*.records.jsonl.stages.jsonl"))
    else:
        files = sorted((run_dir / "calls").glob("*.meta.stages.jsonl"))
    for path in files:
        for record in read_jsonl(path):
            if record["type"] == "startup":
                startups.append(record)
            elif record["type"] == "request":
                tag = record["id"] if mode == "persistent" else path.name[: -len(".meta.stages.jsonl")]
                requests[tag] = record
    return requests, startups


def median(values):
    values = [v for v in values if isinstance(v, (int, float))]
    return statistics.median(values) if values else None


def stats(values):
    values = [v for v in values if isinstance(v, (int, float))]
    if not values:
        return None
    return {"n": len(values), "median": statistics.median(values), "mean": statistics.fmean(values),
            "min": min(values), "max": max(values)}


def rounded(value, digits=4):
    if isinstance(value, float):
        return float(f"{value:.{digits}g}")
    if isinstance(value, dict):
        return {k: rounded(v, digits) for k, v in value.items()}
    if isinstance(value, list):
        return [rounded(v, digits) for v in value]
    return value


def flat_notes(transport, name):
    """All values of note `name` in a transport and its segments."""
    values = list(transport["notes"].get(name, []))
    for segment in transport["segments"]:
        values.extend(segment["notes"].get(name, []))
    return values


def numeric(values):
    out = []
    for value in values:
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            out.append(value)
    return out


def eval_counts(record):
    """Operation counts of one evaluation from its stage record."""
    transports = record["transports"]
    segments = [s for t in transports for s in t["segments"]]
    moved = [t for t in transports if not t.get("on_grid")]
    counts = {
        "transports": len(transports),
        "transports_on_grid": len(transports) - len(moved),
        "segments_per_transport": [t.get("n_segments") for t in moved],
        "segments": sum(t.get("n_segments") or 0 for t in moved),
        "distance": [float(sum((a - b) ** 2 for a, b in zip(t["from"], t["to"])) ** 0.5)
                     for t in moved if t.get("from") and t.get("to")],
        "passes_per_segment": [s["ticks"].get("passes", 0) for s in segments],
        "truncation_iterations_per_segment": [s["ticks"].get("truncation_iterations", 0) for s in segments],
        "truncation_order": [v for s in segments for v in numeric(s["notes"].get("truncation_order", []))[-1:]],
        "series_digits": [v for s in segments for v in numeric(s["notes"].get("series_digits", []))[-1:]],
        "root_series_order": [v for s in segments for v in numeric(s["notes"].get("root_series_order", []))],
        "root_series_digits": [v for s in segments for v in numeric(s["notes"].get("root_series_digits", []))],
        "dimension": [v for s in segments for v in numeric(s["notes"].get("dimension", []))],
        "de_monomials": [v for s in segments for v in numeric(s["notes"].get("de_monomials", []))[-1:]],
        "de_nonzero_entries": [v for s in segments for v in numeric(s["notes"].get("de_nonzero_entries", []))[-1:]],
        "de_precision": [v for s in segments for v in numeric(s["notes"].get("de_precision", [])) if v > 0],
        "boundary_accuracy": [v for s in segments for v in numeric(s["notes"].get("boundary_accuracy", []))],
        "boundary_precision": [v for s in segments for v in numeric(s["notes"].get("boundary_precision", [])) if v > 0],
        "solution_accuracy": [v for s in segments for v in numeric(s["notes"].get("solution_accuracy", []))],
        "solution_precision": [v for s in segments for v in numeric(s["notes"].get("solution_precision", [])) if v > 0],
        "bc_working_precision": [v for s in segments for v in numeric(s["notes"].get("bc_working_precision", []))],
        "singularity_working_precision": [v for t in moved for v in numeric(t["notes"].get("singularity_working_precision", []))],
        "n_letters": [v for t in moved for v in numeric(t["notes"].get("n_letters", []))],
        "n_singular_points": [v for t in moved for v in numeric(t["notes"].get("n_singular_points", []))],
        "grid_points": [v for t in transports for v in numeric(t["notes"].get("grid_points", []))],
        "grid_points_same_region": [v for t in transports for v in numeric(t["notes"].get("grid_points_same_region", []))],
        "series_products": sum(sum(numeric(s["notes"].get("series_products", []))) for s in segments)
        if any(s["notes"].get("series_products") for s in segments) else None,
        "series_products_per_segment": [sum(numeric(s["notes"].get("series_products", []))) for s in segments
                                        if s["notes"].get("series_products")],
        "solution_monomials": [v for s in segments for v in numeric(s["notes"].get("solution_monomials", []))],
        "solve_calls": record["entries"].get("bc_solve", 0),
        "eps_integrations": record["entries"].get("eps_integration", 0),
    }
    counts["restarts"] = sum(max(0, p - 1) for p in counts["passes_per_segment"])
    return counts


def compare_values(values, reference):
    if values is None or reference is None:
        return {"identical": False, "comparable": False}
    if values == reference:
        return {"identical": True, "comparable": True, "max_diff_rel_to_largest": 0.0}
    a, b = [float(v) for v in values], [float(v) for v in reference]
    largest = max(abs(v) for v in b) or 1.0
    return {"identical": False, "comparable": True,
            "max_diff_rel_to_largest": max(abs(x - y) for x, y in zip(a, b)) / largest}


def stage_summary(records, weights=None):
    """Per stage: median seconds, share of the summed time, median fraction; and the same per group."""
    totals = [r["own_wall_s"] for r in records]
    cpu_totals = [r["own_cpu_s"] for r in records]
    names = sorted({k for r in records for k in r["stages"] if not k.startswith("_")})
    summed_total = sum(totals)
    stages = {}
    for name in names:
        times = [r["stages"].get(name, {}).get("wall_s", 0.0) for r in records]
        cpus = [r["stages"].get(name, {}).get("cpu_s", 0.0) for r in records]
        fractions = [t / tot for t, tot in zip(times, totals) if tot]
        stages[name] = {"median_s": statistics.median(times), "share": sum(times) / summed_total if summed_total else None,
                        "median_fraction": statistics.median(fractions) if fractions else None,
                        "cpu_share": sum(cpus) / sum(cpu_totals) if sum(cpu_totals) else None}
    groups = {}
    for group, members in GROUPS.items():
        times = [sum(r["stages"].get(m, {}).get("wall_s", 0.0) for m in members) for r in records]
        if not any(times):
            continue
        fractions = [t / tot for t, tot in zip(times, totals) if tot]
        groups[group] = {"median_s": statistics.median(times), "share": sum(times) / summed_total,
                         "median_fraction": statistics.median(fractions)}
    probe = [r["stages"].get("_probe", {}).get("wall_s", 0.0) for r in records]
    return {"n_evaluations": len(records), "own_wall_s": stats(totals), "own_cpu_s": stats(cpu_totals),
            "probe_s": stats(probe), "stages": stages, "groups": groups}


def count_summary(counts):
    def pooled(key):
        values = []
        for c in counts:
            v = c[key]
            values.extend(v if isinstance(v, list) else [v])
        return stats(values)
    keys = ["transports", "transports_on_grid", "segments", "segments_per_transport", "distance", "passes_per_segment",
            "truncation_iterations_per_segment", "truncation_order", "series_digits", "root_series_order",
            "root_series_digits", "dimension", "de_monomials", "de_nonzero_entries", "de_precision", "boundary_accuracy",
            "boundary_precision", "solution_accuracy", "solution_precision", "bc_working_precision",
            "singularity_working_precision", "n_letters", "n_singular_points", "grid_points", "grid_points_same_region",
            "series_products", "series_products_per_segment", "solution_monomials",
            "solve_calls", "eps_integrations", "restarts"]
    return {key: pooled(key) for key in keys if pooled(key)}


def weighted_profile(per_stratum_records, shares):
    """Stage shares of the table-weighted mean evaluation (stratum means weighted with the table shares)."""
    total, stage_sum = 0.0, {}
    for stratum, records in per_stratum_records.items():
        if not records:
            continue
        w = shares[stratum] / len(records)
        for r in records:
            total += w * r["own_wall_s"]
            for name, value in r["stages"].items():
                if not name.startswith("_"):
                    stage_sum[name] = stage_sum.get(name, 0.0) + w * value["wall_s"]
    groups = {g: sum(stage_sum.get(m, 0.0) for m in members) / total for g, members in GROUPS.items()
              if sum(stage_sum.get(m, 0.0) for m in members)}
    return {"mean_wall_s": total / sum(shares[s] for s in per_stratum_records if per_stratum_records[s]),
            "stage_shares": {k: v / total for k, v in sorted(stage_sum.items(), key=lambda kv: -kv[1])},
            "group_shares": dict(sorted(groups.items(), key=lambda kv: -kv[1]))}


def cmd_reduce(args):
    out = args.out.resolve()
    runs = out / "runs"
    sample = load(args.sample)
    reference = load(args.reference)
    ref_by_id = {r["id"]: r for r in reference["results"]}
    stratum_of = {name: stratum for stratum, names in sample["sample"].items() for name in names}
    shares = {k: v["share_of_table"] for k, v in reference["summary"]["w_plus_z_by_stratum"]["strata"].items()}
    document = {
        "schema": "pp_hj.old_code_profile.v1",
        "description": "Stage-by-stage profile of the old code (two-loop W and Z form factors, one-loop top "
                       "amplitude) on a stratified sample of mc200; see benchmarks/old_code/PROFILE.md",
        "sample": sample,
        "stage_definitions": STAGES,
        "groups": GROUPS,
        "runs": {},
        "validation": {},
        "overhead": {},
        "persistent": {},
        "persistent_repeat": {},
        "per_call": {},
        "startup": {},
    }

    def load_run(name, mode):
        run_dir = runs / name
        header, evals, kernels, end = run_records(run_dir)
        requests, startups = stage_records(run_dir, mode)
        document["runs"][name] = {
            "mode": mode, "channels": header["channels"], "runtree": header["runtree"], "workers": header["workers"],
            "cpus": [c["cpu"] for c in header["cpus"]], "loadavg_start": header["host"]["loadavg"],
            "loadavg_end": end["loadavg"] if end else None, "started_utc": header["started_utc"],
            "wall_s": end["wall_s"] if end else None, "n_evaluations": len(evals),
            "loadavg_1min_at_requests": stats([r["loadavg"][0] for r in requests.values()
                                               if isinstance(r.get("loadavg"), list) and r["loadavg"]]),
        }
        return header, evals, kernels, requests, startups

    # ---------------------------------------------------------------- persistent runs (instrumented + control)
    for target, group, run_name, control_name in (("persistent", "W+Z", args.ew_run, args.ew_control),
                                                  ("persistent", "top", args.top_run, args.top_control),
                                                  ("persistent_repeat", "W+Z", args.ew_repeat, None)):
        if not run_name or not (runs / run_name).exists():
            continue
        label = group if target == "persistent" else f"{group} repeat"
        _, evals, kernels, requests, startups = load_run(run_name, "persistent")
        control = {}
        if control_name and (runs / control_name).exists():
            _, cevals, _, _, _ = load_run(control_name, "persistent")
            control = {(e["point_id"], e["channel"]): e for e in cevals}
        joined, validation, overhead = [], [], []
        for e in evals:
            tag = f"{e['point_id']}.{e['channel']}"
            record = requests.get(tag)
            ref = ref_by_id[e["point_id"]][e["channel"]].get("persistent")
            check = compare_values(e["values"] if e["status"] == "ok" else None, ref.get("values") if ref else None)
            warm = e["point_id"] not in stratum_of
            validation.append({"id": e["point_id"], "channel": e["channel"], "warmup": warm, "status": e["status"], **check})
            c = control.get((e["point_id"], e["channel"]))
            row = {"id": e["point_id"], "channel": e["channel"], "warmup": warm, "index_in_kernel": e["index_in_kernel"],
                   "wall_s": e["wall_s"], "cpu_s": e["user_s"] + e["sys_s"] if e["user_s"] is not None else None,
                   "reference_wall_s": ref.get("wall_s") if ref else None,
                   "reference_cpu_s": ok_cpu(ref),
                   "control_wall_s": c["wall_s"] if c else None,
                   "control_cpu_s": (c["user_s"] + c["sys_s"]) if c and c.get("user_s") is not None else None,
                   "profiled_own_wall_s": record["own_wall_s"] if record else None,
                   "probe_s": record["stages"].get("_probe", {}).get("wall_s", 0.0) if record else None}
            if c:
                row["control_identical_values"] = (c["values"] == e["values"])
            overhead.append(row)
            if record and not warm and e["status"] == "ok":
                joined.append((stratum_of[e["point_id"]], e, record))
        n_ok = sum(1 for v in validation if v["identical"])
        document["validation"][label] = {
            "n_evaluations": len(validation), "n_identical_printed_digits": n_ok,
            "max_diff_rel_to_largest": max((v.get("max_diff_rel_to_largest") or 0.0) for v in validation if v["comparable"]) if validation else None,
            "not_identical": [v for v in validation if not v["identical"]]}
        measured = [r for r in overhead if not r["warmup"] and r["cpu_s"]]

        def ratio(key_a, key_b):
            values = [r[key_a] / r[key_b] for r in measured if r.get(key_a) and r.get(key_b)]
            return stats(values)
        document["overhead"][label] = {
            "instrumented_over_control_cpu": ratio("cpu_s", "control_cpu_s"),
            "instrumented_over_control_wall": ratio("wall_s", "control_wall_s"),
            "control_over_reference_cpu": ratio("control_cpu_s", "reference_cpu_s"),
            "instrumented_over_reference_cpu": ratio("cpu_s", "reference_cpu_s"),
            "instrumented_over_reference_wall": ratio("wall_s", "reference_wall_s"),
            "sum_ratio_instrumented_over_control_cpu": (sum(r["cpu_s"] for r in measured if r.get("control_cpu_s")) /
                                                       sum(r["control_cpu_s"] for r in measured if r.get("control_cpu_s")))
            if any(r.get("control_cpu_s") for r in measured) else None,
            "sum_ratio_instrumented_over_reference_cpu": (sum(r["cpu_s"] for r in measured if r.get("reference_cpu_s")) /
                                                         sum(r["reference_cpu_s"] for r in measured if r.get("reference_cpu_s"))),
            "profiled_share_of_request_wall": stats([r["profiled_own_wall_s"] / r["wall_s"] for r in measured
                                                     if r.get("profiled_own_wall_s") and r.get("wall_s")]),
            "probe_share_of_request_wall": stats([r["probe_s"] / r["wall_s"] for r in measured
                                                  if r.get("probe_s") is not None and r.get("wall_s")]),
            "control_identical_values": sum(1 for r in overhead if r.get("control_identical_values")),
            "rows": overhead,
        }
        # Stage tables: per stratum and overall, per channel group.
        by_stratum = {}
        for stratum, e, record in joined:
            by_stratum.setdefault(stratum, []).append(record)
        section = {"by_stratum": {}, "all": None, "table_weighted": None}
        for stratum in sorted(by_stratum):
            records = by_stratum[stratum]
            section["by_stratum"][stratum] = dict(stage_summary(records),
                                                  counts=count_summary([eval_counts(r) for r in records]),
                                                  share_of_table=shares.get(stratum))
        everything = [r for records in by_stratum.values() for r in records]
        if everything:
            section["all"] = dict(stage_summary(everything), counts=count_summary([eval_counts(r) for r in everything]))
            section["table_weighted"] = weighted_profile(by_stratum, shares)
        # Per transport: time against segments (where the cost of a transport comes from).
        transports = []
        for stratum, e, record in joined:
            for t in record["transports"]:
                dims = numeric(flat_notes(t, "dimension"))
                letters = numeric(t["notes"].get("n_letters", []))
                transports.append({"stratum": stratum, "id": e["point_id"], "channel": e["channel"],
                                   "family": t["family"], "crossing": t["crossing"], "segments": t.get("n_segments"),
                                   "wall_s": t["wall_s"], "on_grid": t.get("on_grid"),
                                   "dimension": dims[0] if dims else None, "n_letters": letters[0] if letters else None})
        section["transports"] = {
            "n": len(transports),
            "wall_s_per_segment": stats([t["wall_s"] / t["segments"] for t in transports if t["segments"]]),
            "by_family": {fam: {"wall_s": stats([t["wall_s"] for t in transports if t["family"] == fam]),
                                "segments": stats([t["segments"] for t in transports if t["family"] == fam]),
                                "dimension": stats([t["dimension"] for t in transports if t["family"] == fam]),
                                "n_letters": stats([t["n_letters"] for t in transports if t["family"] == fam]),
                                "share_of_transport_time": sum(t["wall_s"] for t in transports if t["family"] == fam)
                                / sum(t["wall_s"] for t in transports)}
                          for fam in sorted({t["family"] for t in transports})},
            "by_crossing": {str(cr): {"wall_s": stats([t["wall_s"] for t in transports if t["crossing"] == cr]),
                                      "segments": stats([t["segments"] for t in transports if t["crossing"] == cr])}
                            for cr in sorted({t["crossing"] for t in transports})},
        }
        if group == "top":
            # Grid lookup: did a crossing start from a point added by an earlier crossing of the same call?
            from_call, total = 0, 0
            for stratum, e, record in joined:
                ends = []
                for t in record["transports"]:
                    total += 1
                    if t.get("from") and any(max(abs(a - b) for a, b in zip(t["from"], end)) < 1e-12 for end in ends):
                        from_call += 1
                    if t.get("to"):
                        ends.append(t["to"])
            section["grid"] = {"crossings": total, "started_from_a_point_of_the_same_call": from_call}
        document[target][group] = section
        if startups:
            document["startup"][label] = {
                "n_kernels": len(startups),
                "session_time_at_ready_s": stats([s["session_time_s"] for s in startups]),
                "kernel_start_s": stats([s["session_time_at_init_s"] for s in startups]),
                "stages": {name: stats([s["stages"].get(name, {}).get("wall_s") for s in startups])
                           for name in sorted({k for s in startups for k in s["stages"]})},
                "settings": startups[0].get("settings"),
            }

    # ---------------------------------------------------------------- per-call (system-call) runs
    for group, run_name in (("W+Z", args.ew_syscall), ("top", args.top_syscall)):
        if not run_name or not (runs / run_name).exists():
            continue
        _, evals, _, requests, _ = load_run(run_name, "syscall")
        rows, validation = [], []
        for e in evals:
            tag = f"{e['point_id']}.{e['channel']}"
            record = requests.get(tag)
            ref = ref_by_id[e["point_id"]][e["channel"]].get("syscall")
            check = compare_values(e["values"] if e["status"] == "ok" else None, ref.get("values") if ref else None)
            validation.append({"id": e["point_id"], "channel": e["channel"], "status": e["status"], **check})
            if not record or e["status"] != "ok":
                continue
            wall = e["wall_s"]
            start = record["session_time_at_init_s"]
            exit_s = wall - record["session_time_at_end_s"]
            stages = {k: v["wall_s"] for k, v in record["stages"].items() if not k.startswith("_")}
            startup = sum(stages.get(k, 0.0) for k in ("script_head", "load_package", "load_de_matrices",
                                                       "load_grid_index", "load_ff_expressions"))
            rows.append({"id": e["point_id"], "channel": e["channel"], "stratum": stratum_of.get(e["point_id"]),
                         "process_wall_s": wall, "process_cpu_s": e["user_s"] + e["sys_s"],
                         "kernel_start_s": start, "process_exit_s": exit_s, "loading_s": startup,
                         "parse_inputs_s": stages.get("parse_inputs", 0.0),
                         "transports_s": sum(v for k, v in stages.items() if STAGE_GROUP.get(k) not in
                                             ("inputs and per-family setup", "masters, projection, output")),
                         "reference_wall_s": ref.get("wall_s") if ref else None,
                         "stages": stages})
        n_ok = sum(1 for v in validation if v["identical"])
        document["validation"][f"{group} per call"] = {
            "n_evaluations": len(validation), "n_identical_printed_digits": n_ok,
            "not_identical": [v for v in validation if not v["identical"]]}
        if rows:
            fractions = {}
            for key in ("kernel_start_s", "loading_s", "parse_inputs_s", "process_exit_s", "transports_s"):
                fractions[key] = stats([r[key] / r["process_wall_s"] for r in rows])
            loading = {}
            for name in ("script_head", "load_package", "load_de_matrices", "load_grid_index", "load_ff_expressions"):
                loading[name] = stats([r["stages"].get(name, 0.0) for r in rows])
            document["per_call"][group] = {
                "n_calls": len(rows),
                "process_wall_s": stats([r["process_wall_s"] for r in rows]),
                "kernel_start_s": stats([r["kernel_start_s"] for r in rows]),
                "loading_s": stats([r["loading_s"] for r in rows]),
                "loading_stages_s": loading,
                "parse_inputs_s": stats([r["parse_inputs_s"] for r in rows]),
                "transports_s": stats([r["transports_s"] for r in rows]),
                "process_exit_s": stats([r["process_exit_s"] for r in rows]),
                "fraction_of_call": fractions,
                "instrumented_over_reference_wall": stats([r["process_wall_s"] / r["reference_wall_s"] for r in rows
                                                           if r.get("reference_wall_s")]),
                "rows": rows,
            }
    document = rounded(document)
    full = out / "old_profile_full.json"
    full.write_text(json.dumps(document, indent=1) + "\n")
    target = out / "old_profile.json"
    text = json.dumps(small(document), indent=1)
    # Lists of plain values on one line.
    text = re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda m: "[" + " ".join(m.group(1).split()) + "]", text)
    target.write_text(text + "\n")
    print(f"wrote {target} and {full}")
    if args.markdown:
        pathlib.Path(args.markdown).write_text(markdown(document))
        print(f"wrote {args.markdown}")


def small(document):
    """The reduced document: no per-evaluation rows, statistics as median/min/max, three significant digits."""
    def trim_stats(value):
        if isinstance(value, dict):
            if {"median", "min", "max", "n"} <= set(value):
                return {k: value[k] for k in ("n", "median", "min", "max")}
            return {k: trim_stats(v) for k, v in value.items() if k not in ("rows", "not_identical")}
        if isinstance(value, list):
            return [trim_stats(v) for v in value]
        return value
    reduced = trim_stats(json.loads(json.dumps(document)))
    for group_name, section in reduced.get("persistent_repeat", {}).items():
        reduced["persistent_repeat"][group_name] = {"all": section.get("all"), "table_weighted": section.get("table_weighted")}
    for section in list(reduced.get("persistent", {}).values()) + list(reduced.get("persistent_repeat", {}).values()):
        for part in list(section.get("by_stratum", {}).values()) + [section.get("all") or {}]:
            part["stages"] = {k: [v["median_s"], v["share"]] for k, v in part.get("stages", {}).items()}
            part["groups"] = {k: [v["median_s"], v["share"]] for k, v in part.get("groups", {}).items()}
            part["counts"] = {k: [v["median"], v["min"], v["max"]] for k, v in part.get("counts", {}).items()}
    reduced["fields"] = {"stages, groups": "[median seconds per evaluation, share of the summed time]",
                         "counts": "[median, min, max] over the evaluations (per evaluation, per transport or per "
                                   "segment, as the name says)",
                         "statistics elsewhere": "n, median, min, max"}
    for name, validation in document.get("validation", {}).items():
        reduced["validation"][name]["not_identical"] = len(validation.get("not_identical", []))
    reduced["note"] = ("Reduced from old_profile_full.json (raw outputs, SCRATCHPAD/work/speedup/old): per-evaluation "
                       "rows dropped, statistics shortened to n/median/min/max.")
    return rounded(reduced, 3)


# ------------------------------------------------------------------------------------------------ markdown
def fmt_s(value):
    if value is None:
        return "-"
    return f"{value:.3g}" if value < 10 else f"{value:.0f}"


def fmt_pct(value):
    return "-" if value is None else (f"{100 * value:.1f}" if value >= 0.001 else "<0.1")


def markdown(document):
    lines = []
    order = ["bulk", "threshold", "threshold_deep", "collinear", "tev", "multi_tev"]
    for group, section in document["persistent"].items():
        strata = [s for s in order if s in section["by_stratum"]]
        lines.append(f"### {group}: stage groups per stratum (persistent mode)\n")
        lines.append("Median seconds per evaluation, and in brackets the share of the stratum's summed time (%).\n")
        lines.append("| stage group | " + " | ".join(strata) + " | all | table-weighted share |")
        lines.append("| --- |" + " --- |" * (len(strata) + 2))
        for name in GROUPS:
            cells = []
            for s in strata:
                g = section["by_stratum"][s]["groups"].get(name)
                cells.append(f"{fmt_s(g['median_s'])} ({fmt_pct(g['share'])})" if g else "-")
            g = section["all"]["groups"].get(name)
            cells.append(f"{fmt_s(g['median_s'])} ({fmt_pct(g['share'])})" if g else "-")
            cells.append(fmt_pct(section["table_weighted"]["group_shares"].get(name)))
            lines.append(f"| {name} | " + " | ".join(cells) + " |")
        cells = [fmt_s(section["by_stratum"][s]["own_wall_s"]["median"]) for s in strata]
        lines.append("| **total** | " + " | ".join(cells) + f" | {fmt_s(section['all']['own_wall_s']['median'])} | 100 |")
        lines.append("")
        lines.append(f"### {group}: individual stages (all strata pooled; share of the summed time, %)\n")
        lines.append("| stage | median s | share | table-weighted share | median fraction |")
        lines.append("| --- | --- | --- | --- | --- |")
        stages = section["all"]["stages"]
        for name in sorted(stages, key=lambda k: -(stages[k]["share"] or 0)):
            st = stages[name]
            if (st["share"] or 0) < 0.0005:
                continue
            lines.append(f"| {name} | {fmt_s(st['median_s'])} | {fmt_pct(st['share'])} | "
                         f"{fmt_pct(section['table_weighted']['stage_shares'].get(name))} | {fmt_pct(st['median_fraction'])} |")
        lines.append("")
        lines.append(f"### {group}: operation counts per stratum (median; max in brackets)\n")
        keys = ["segments", "segments_per_transport", "truncation_order", "truncation_iterations_per_segment",
                "restarts", "solve_calls", "series_digits", "de_monomials"]
        lines.append("| count | " + " | ".join(strata) + " | all |")
        lines.append("| --- |" + " --- |" * (len(strata) + 1))
        for key in keys:
            cells = []
            for s in strata + ["all"]:
                c = (section["by_stratum"][s] if s != "all" else section["all"])["counts"].get(key)
                cells.append(f"{c['median']:.4g} ({c['max']:.4g})" if c else "-")
            lines.append(f"| {key} | " + " | ".join(cells) + " |")
        lines.append("")
        lines.append(f"### {group}: precision and sizes (all strata pooled; median, min to max)\n")
        lines.append("| quantity | median | min | max |")
        lines.append("| --- | --- | --- | --- |")
        for key in ("series_digits", "de_precision", "boundary_accuracy", "boundary_precision", "solution_accuracy",
                    "bc_working_precision", "singularity_working_precision", "root_series_order", "root_series_digits",
                    "dimension", "de_nonzero_entries", "de_monomials", "solution_monomials", "series_products_per_segment",
                    "series_products", "n_letters", "grid_points", "grid_points_same_region", "distance"):
            c = section["all"]["counts"].get(key)
            if c:
                lines.append(f"| {key} | {c['median']:.4g} | {c['min']:.4g} | {c['max']:.4g} |")
        fams = section["transports"]["by_family"]
        lines.append("")
        lines.append("| family | masters | letters | segments per transport (median, max) | share of transport time |")
        lines.append("| --- | --- | --- | --- | --- |")
        for fam, f in fams.items():
            dim = f["dimension"]["median"] if f.get("dimension") else None
            let = f["n_letters"]["median"] if f.get("n_letters") else None
            seg = f["segments"]
            lines.append(f"| {fam} | {dim} | {let} | {seg['median']:.3g}, {seg['max']:.3g} | {fmt_pct(f['share_of_transport_time'])} |")
        lines.append("")
    for group, repeat in document.get("persistent_repeat", {}).items():
        first = document["persistent"].get(group)
        if not first or not repeat.get("all"):
            continue
        lines.append(f"### {group}: repetition (second instrumented run, 8 kernels, no control)\n")
        lines.append("Share of the summed time (%), all strata pooled, and table-weighted share (%), in both runs.\n")
        lines.append("| stage group | first run | repetition | first run, table-weighted | repetition, table-weighted |")
        lines.append("| --- | --- | --- | --- | --- |")
        for name in GROUPS:
            a, b = first["all"]["groups"].get(name), repeat["all"]["groups"].get(name)
            if not a and not b:
                continue
            lines.append(f"| {name} | {fmt_pct(a['share'] if a else None)} | {fmt_pct(b['share'] if b else None)} | "
                         f"{fmt_pct(first['table_weighted']['group_shares'].get(name))} | "
                         f"{fmt_pct(repeat['table_weighted']['group_shares'].get(name))} |")
        lines.append("")
        lines.append("| count (repetition, pooled) | median | min | max |")
        lines.append("| --- | --- | --- | --- |")
        for key in ("series_products", "series_products_per_segment", "solution_monomials", "de_monomials"):
            c = repeat["all"]["counts"].get(key)
            if c:
                lines.append(f"| {key} | {c['median']:.4g} | {c['min']:.4g} | {c['max']:.4g} |")
        lines.append("")
    for group, pc in document.get("per_call", {}).items():
        lines.append(f"### {group}: system-call mode, one kernel start per evaluation ({pc['n_calls']} calls)\n")
        lines.append("| part of a call | median s | median fraction of the call (%) |")
        lines.append("| --- | --- | --- |")
        frac = pc["fraction_of_call"]
        rows = [("kernel start (session time when the script starts)", pc["kernel_start_s"], frac.get("kernel_start_s")),
                ("loading: package, DE matrices, grid index, form factors", pc["loading_s"], frac.get("loading_s")),
                ("parse_inputs (first use of ImportString CSV and friends)", pc.get("parse_inputs_s"), frac.get("parse_inputs_s")),
                ("transports (all transport stage groups)", pc.get("transports_s"), frac.get("transports_s")),
                ("process exit after the last output", pc["process_exit_s"], frac.get("process_exit_s"))]
        for label, st, fr in rows:
            if st:
                lines.append(f"| {label} | {fmt_s(st['median'])} | {fmt_pct(fr['median']) if fr else '-'} |")
        lines.append(f"| whole process (wait4 wall) | {fmt_s(pc['process_wall_s']['median'])} | 100 |")
        lines.append("")
        lines.append("| loading stage | median s |")
        lines.append("| --- | --- |")
        for name, st in pc["loading_stages_s"].items():
            if st and st["median"]:
                lines.append(f"| {name} | {fmt_s(st['median'])} |")
        lines.append("")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("setup", help="build the instrumented run tree")
    p.add_argument("--base", type=pathlib.Path, default=BASE_TREE, help="baseline run tree (read only)")
    p.add_argument("--tree", type=pathlib.Path, default=OUT_DEFAULT / "runtree", help="instrumented run tree to create")
    p.set_defaults(func=cmd_setup)
    p = sub.add_parser("sample", help="choose the profiled points")
    p.add_argument("--reference", type=pathlib.Path, default=BENCH / "reference" / "mc200.json")
    p.add_argument("--out", type=pathlib.Path, default=OUT_DEFAULT / "sample.json")
    p.set_defaults(func=cmd_sample)
    p = sub.add_parser("run", help="run the sample through run_benchmark.py")
    p.add_argument("--sample", type=pathlib.Path, default=OUT_DEFAULT / "sample.json")
    p.add_argument("--mode", choices=("persistent", "syscall"), default="persistent")
    p.add_argument("--channels", default="Z,W", help="Z,W or top")
    p.add_argument("--name", required=True, help="name of the instrumented run")
    p.add_argument("--control", help="also run the baseline run tree at the same time, under this name")
    p.add_argument("--workers", type=int, default=4, help="kernels per run (at most 8 kernels in all)")
    p.add_argument("--ids", help="comma list of point ids instead of the whole sample")
    p.add_argument("--tree", type=pathlib.Path, default=OUT_DEFAULT / "runtree")
    p.add_argument("--base", type=pathlib.Path, default=BASE_TREE)
    p.add_argument("--out", type=pathlib.Path, default=OUT_DEFAULT)
    p.set_defaults(func=cmd_run)
    p = sub.add_parser("reduce", help="stage tables, validation, overhead")
    p.add_argument("--sample", type=pathlib.Path, default=OUT_DEFAULT / "sample.json")
    p.add_argument("--reference", type=pathlib.Path, default=BENCH / "reference" / "mc200.json")
    p.add_argument("--out", type=pathlib.Path, default=OUT_DEFAULT)
    p.add_argument("--ew-run", default="prof_ew_per")
    p.add_argument("--ew-control", default="ctl_ew_per")
    p.add_argument("--top-run", default="prof_top_per")
    p.add_argument("--top-control", default="ctl_top_per")
    p.add_argument("--ew-repeat", default="prof_ew_per2", help="a second instrumented W, Z run (8 kernels, no control)")
    p.add_argument("--ew-syscall", default="prof_ew_sys")
    p.add_argument("--top-syscall", default="prof_top_sys")
    p.add_argument("--markdown", type=pathlib.Path, help="also write the tables as Markdown")
    p.set_defaults(func=cmd_reduce)
    args = parser.parse_args()
    if getattr(args, "workers", 1) * (2 if getattr(args, "control", None) else 1) > 8:
        raise SystemExit("at most 8 kernels at once")
    args.func(args)


if __name__ == "__main__":
    sys.exit(main())

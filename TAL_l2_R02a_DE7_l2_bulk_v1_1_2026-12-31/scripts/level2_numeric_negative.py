#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Negative controls that inject non-finite values into the running level-2 numerical crosscheck."""
from contextlib import ExitStack
import copy
import math
from fractions import Fraction
import numpy as np
import level2_crosscheck as lc

# name, injection path, injected value, expected failing stage, point
CONTROLS=[
    ("raw_grid_NaN","grid",complex(float("nan"),0),"grid",0),
    ("raw_grid_Inf","grid",complex(float("inf"),0),"grid",0),
    ("raw_grid_negative_Inf","grid",complex(float("-inf"),0),"grid",1),
    ("raw_grid_imaginary_NaN","grid",complex(0,float("nan")),"grid",1),
    ("raw_Fourier_NaN","Fourier",complex(float("nan"),0),"Fourier",0),
    ("raw_Fourier_Inf","Fourier",complex(float("inf"),0),"Fourier",1),
    ("scaled_Fourier_overflow","scaled",complex(1e305,0),"scaled Fourier",0),
    ("reference_coefficient_overflow","reference",None,"reference coefficient",0),
    ("individual_error_overflow","difference",complex(1e306,0),"individual error",1),
]

def run_controls(fresh):
    errors=[]
    base=dict(fresh["level2"])
    base["_base"]={i:fresh["level1"][f"case{i}_none"]["original"] for i in (0,1)}
    original_evaluate=lc.evaluate
    original_fft=np.fft.fft2

    def restore():
        lc.evaluate=original_evaluate
        np.fft.fft2=original_fft
    # Reuse the actual returned values of this control run only; every injected value
    # is applied afterwards to a copy of an actually evaluated grid sample.
    cache={}

    def actual(case,v,s):
        key=(case,v,s)
        if key not in cache:
            cache[key]=original_evaluate(case,v,s).copy()
        return cache[key].copy()

    def baseline_ok(label):
        with ExitStack() as stack:
            stack.callback(restore)
            lc.evaluate=actual
            try:
                data,checks=lc.run(base)
                expected_keys={f"level2_case{case}_separate_numeric_{k}"
                               for case in (0,1) for k in ("EH","I1","I2","I3","I4","GHY")}
                ok=(set(checks)==expected_keys and all(v is True for v in checks.values())
                    and data==fresh["level2"]["separate_numerical_crosscheck"])
            except Exception as exc:
                print(f"[numeric control] {label}: failed: {type(exc).__name__}: {exc}")
                ok=False
        print(f"[numeric control] {label}: {'passed' if ok else 'FAILED'}")
        if not ok:
            errors.append(f"numeric control failed: {label}")

    with ExitStack() as outer:
        outer.callback(restore)
        for name,path,value,stage,case in CONTROLS:
            local=copy.deepcopy(base)
            injected=[]
            grid_index=(5,3,0)
            # Inject after earlier grid points have produced finite values.
            count=[0]
            target_call=case*16*6+grid_index[0]*6+grid_index[1]

            def injected_evaluate(c,v,s):
                sample=actual(c,v,s)
                index=count[0]
                count[0]+=1
                if path=="grid" and index==target_call:
                    sample[grid_index[2]]=value
                    injected.append(c)
                return sample

            fft_case=[0]
            def injected_fft(*args,**kwargs):
                result=original_fft(*args,**kwargs)
                c=fft_case[0]
                fft_case[0]+=1
                if c==case and path in ("Fourier","scaled","difference"):
                    result=result.copy()
                    # The returned transform is normalized by (16*6) after this call.
                    index=(6,2,0) if path=="scaled" else (2,1,0)
                    result[index]=value*16*6
                    injected.append(c)
                return result

            if path=="reference":
                local["differences"][f"case{case}_all"]["EH"]["v2_s1"]=str(10**400)
                injected.append(case)
            if path=="difference":
                local["differences"][f"case{case}_all"]["EH"]["v2_s1"]=str(-(10**308))
                scaled=value/( .25**2 * .2)
                reference=float(Fraction(local["differences"][f"case{case}_all"]["EH"]["v2_s1"]))
                if not (np.isfinite(scaled) and math.isfinite(reference)):
                    errors.append(f"{name}: overflow test did not start from finite operands")

            detected=False
            detail=""
            with ExitStack() as stack:
                stack.callback(restore)
                try:
                    lc.evaluate=injected_evaluate
                    np.fft.fft2=injected_fft
                    lc.run(local)
                    detail="crosscheck returned without raising"
                except lc.NonFiniteCrosscheckError as exc:
                    detected=(injected==[case] and exc.stage==stage and exc.case==case)
                    detail=str(exc)
                except Exception as exc:
                    detail=f"unexpected {type(exc).__name__}: {exc}"
            if lc.evaluate is not original_evaluate or np.fft.fft2 is not original_fft:
                detected=False
                detail+="; injected functions were not restored"
            print(f"[negative control] {name}: {'detected' if detected else 'NOT detected'} [{detail}]")
            if not detected:
                errors.append(f"negative control not detected: {name}")
        baseline_ok("unmodified numerical path after restored injections")
    return errors

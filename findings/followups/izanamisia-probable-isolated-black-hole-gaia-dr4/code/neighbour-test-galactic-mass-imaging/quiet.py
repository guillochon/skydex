"""Below-normal priority without Windows 'EcoQoS' throttling (own process only)."""
import ctypes,psutil
def quiet():
    import os
    if os.name!='nt': return os.nice(10)
    p=psutil.Process(); p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); p.cpu_affinity(list(range(12)))
    class S(ctypes.Structure): _fields_=[('v',ctypes.c_ulong),('c',ctypes.c_ulong),('s',ctypes.c_ulong)]
    k=ctypes.windll.kernel32; k.GetCurrentProcess.restype=ctypes.c_void_p; s=S(1,1,0)
    k.SetProcessInformation.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_ulong]
    return k.SetProcessInformation(k.GetCurrentProcess(),4,ctypes.byref(s),ctypes.sizeof(s))

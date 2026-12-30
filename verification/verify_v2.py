"""Run all v2 verifiers in a fixed order."""
import subprocess,sys
for name in ('small','sieve','pade2','spectral','search','diagonal','packagecheck'):
    print('===',name,flush=True)
    subprocess.run([sys.executable,'-B',name+'.py'],check=True)

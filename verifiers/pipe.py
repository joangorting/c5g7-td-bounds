"""Frame the binary stream. Save the first piece and first hold junction for cross-checks."""
import sys, hashlib
with open('pieces.sha256','w') as log:
    def frame(n):
        b=sys.stdin.buffer.read(n)
        if len(b)!=n: raise ValueError("short frame")
        print(hashlib.sha256(b).hexdigest(),file=log)
        sys.stdout.buffer.write(b)
        return b
    n=27170*8
    first=frame(n)+frame(8+5*n)
    open('spot.bin','wb').write(first)
    while sys.stdin.buffer.peek(1):
        rec=frame(8+5*n)
        if int.from_bytes(rec[:8],'little')==2*10**12:
            open('hold.bin','wb').write(rec+frame(8+5*n))

"""Convert the unmodified QuantLib 1.44 SABR absorption table to portable text."""
from pathlib import Path
import hashlib
import re
import sys

src=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(src).hexdigest()=="2c744f3d809cccd0959cb8220c4735e7cd26a861b40e72e301c1c019f767c388"
data=src.decode().split("sabrabsprob[] = {",1)[1].split("};",1)[0]
numbers=re.findall(r"\d+",data)
assert len(numbers)==1209600 and all(0<=int(x)<=2500000 for x in numbers)
print("QF_SABR_D0_V1",len(numbers),sum(map(int,numbers)))
for i in range(0,len(numbers),32):
    print(" ".join(numbers[i:i+32]))

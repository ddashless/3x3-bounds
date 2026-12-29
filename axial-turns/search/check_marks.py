# check_marks.py FILE LIMIT : check_sample.py with the file name and the length limit as parameters.
import sys
s=open('check_sample.py').read();fn,n=sys.argv[1:]
assert s.count("'sample.txt'")==1 and s.count('len(W)>15')==1
print(fn,'limit',n,end=': ');exec(s.replace("'sample.txt'",repr(fn)).replace('len(W)>15','len(W)>%d'%int(n)))

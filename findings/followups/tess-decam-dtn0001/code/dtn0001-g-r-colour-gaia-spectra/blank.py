import numpy as np,phot,sys
f,name,ra,de=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4])
phot.F[name]=(f,'g18m',1,43,ra,de,'f18')
phot.main(name)

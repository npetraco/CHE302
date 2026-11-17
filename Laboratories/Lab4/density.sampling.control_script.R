library(che302r)
library(parallel)
library(doSNOW)
library(rgl)


n    <- 3
l    <- 1
m    <- (1)
rmax <- 75

# Sample the orbital density:
orb.pdf         <- generate.orbital.pdf(n, l, m, rmax)
density.samples <- sample.orbital.density(n, l, m, printQ = T, orb.func.info = orb.pdf, algorithm="ais", type="parallel", ais.num.samples = 5000, num.processes = 4)
cols            <- sample.colors(n, l, orb.pdf, density.samples[,4], plotR=T)

# Sample in cartesian coordinates
x               <- density.samples[,1]
y               <- density.samples[,2]
z               <- density.samples[,3]

#Plot the sampled orbital density:
#2D
plot(x,y, col=cols, pch=1)
plot(x,z, col=cols, pch=1)
plot(y,z, col=cols, pch=1)

#3D
plot3d(x,y,z,type="s",radius=0.2, col=cols, xlab="x",ylab="y",zlab="z")


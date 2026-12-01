from numpy import reshape,shape,transpose
from knmzpd import knmvec,dknmvec,ynmvec
from inmzpd import inmvec,jnmvec

def Inm(za,zb,b,n,m):
    res=inmvec(za,zb,b,n,m)
    if (shape(za) ==()):
        res=res[0]
        return res
    res=reshape(res,shape(transpose(za)))
    res=transpose(res)
    return res

def Jnm(za,zb,b,n,m):
    res=jnmvec(za,zb,b,n,m)
    if (shape(za) ==()):
        res=res[0]
        return res
    res=reshape(res,shape(transpose(za)))
    res=transpose(res)
    return res

def Knm(za,zb,zc,zd,b,n,m):
    res=knmvec(za,zb,zc,zd,b,n,m)
    if (shape(za) ==()):
        res=res[0]
        return res
    res=reshape(res,shape(transpose(za)))
    res=transpose(res)
    return res

def dKnm(za,zb,zc,zd,b,n,m):
    res=dknmvec(za,zb,zc,zd,b,n,m)
    if (shape(za) ==()):
        res=res[0]
        return res
    res=reshape(res,shape(transpose(za)))
    res=transpose(res)
    return res

def Ynm(za,zb,zc,zd,b,n,m):
    res=ynmvec(za,zb,zc,zd,b,n,m)
    if (shape(za) ==()):
        res=res[0]
        return res
    res=reshape(res,shape(transpose(za)))
    res=transpose(res)
    return res

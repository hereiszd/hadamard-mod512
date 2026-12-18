from joint_projection import *
def configs(r,p,a,b,w,g):
    k=[min(i,r*p-i) for i in w]
    opts=[signatures(r,p,a,b,i,g) for i in k]
    d=defaultdict(list)
    for x,y in product(*opts[:2]):d[x[0]+y[0],x[1]+y[1]].append((x,y))
    for z,t in product(*opts[2:]):
        for x,y in d.get(((r-1)*g-z[0]-t[0],(p-1)*g-z[1]-t[1]),()):
            yield tuple((((j*j+v)//p)-j,((j*j+u)//r)-j) for j,(u,v) in zip(k,(x,y,z,t)))
if __name__=='__main__':
    for n,k,used,out in cases(sys.argv[1]):
        if n not in (5276,6476,10748):continue
        for q in used:
            for t in out[q]:
                if len(t)==3 or t[5] not in [[29,166,173,311],[31,166,169,313],[27,169,174,309],[15,70,145,193],[118,259,259,259],[91,156,341,391],[7,7,75,166],[182,185,305,519],[266,311,319,551]]:continue
                z=list(configs(*t[1:7]))
                print(n,label(t),t[5],len(z),[len(set(x)) for x in zip(*z)],z[:1])

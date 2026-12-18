// Meet in the middle for supplementary difference families on product fields.
// The two axis overlap totals are exact. A 64-bit linear hash filters the rest.
// Only an explicit, independently replayed witness can certify an order.
using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
class ProductPairs {
    struct Item {
        public ulong mask,hash;
        public Item(ulong m,ulong h){mask=m;hash=h;}
    }
    class Bin {
        public int x,y,id;
        public List<Item> items=new List<Item>();
        public HashSet<ulong> keys=new HashSet<ulong>();
    }
    int d,r,p,g,lambda;
    ulong goal;
    int[] w,ix,total,k;
    int[,] X,Y;
    ulong[,] H;
    bool[,] feasible;
    List<Bin>[] lists=new List<Bin>[4];
    Dictionary<long,Bin> bins;
    int slot,lowerX,lowerY;
    long count;
    static long Key(int x,int y){return ((long)x<<32)+(uint)y;}
    void Visit(int start,int need,ulong mask,ulong hash,int x,int y) {
        if(need==0){
            count++;
            if(x>lowerX || y>lowerY)return;
            long key=Key(x,y);
            Bin b;
            if(!bins.TryGetValue(key,out b)){
                b=new Bin{x=x,y=y,id=bins.Count};
                bins[key]=b;
            }
            if(b.keys.Add(hash))b.items.Add(new Item(mask,hash));
            return;
        }
        for(int j=start;j<d && total[j]>=need;j++){
            int t=ix[j],left=need-w[t];
            if(left<0 || !feasible[j+1,left])continue;
            ulong h=hash+H[t,t];
            int a=x+X[t,t],b=y+Y[t,t];
            for(ulong v=mask;v!=0;v&=v-1){
                int u=pos[((v & (0UL-v))*0x03f79d71b4cb0a89UL)>>58];
                h+=H[t,u];a+=X[t,u];b+=Y[t,u];
            }
            Visit(j+1,left,mask|(1UL<<t),h,a,b);
        }
    }
    int[] pos=new int[64];
    class Pair {
        public Bin a,b;
        public long size;
        public Pair(Bin x,Bin y){a=x;b=y;size=(long)x.items.Count*y.items.Count;}
    }
    class Bucket {
        public long size;
        public List<Pair> pairs=new List<Pair>();
    }
    Dictionary<long,Bucket> Pairs(int i,int j,bool right){
        var res=new Dictionary<long,Bucket>();
        foreach(var a in lists[i])foreach(var b in lists[j]){
            int x=a.x+b.x,y=a.y+b.y;
            if(x>lambda*(r-1)||y>lambda*(p-1))continue;
            if(right){x=lambda*(r-1)-x;y=lambda*(p-1)-y;}
            long id=Key(x,y);
            Bucket z;
            if(!res.TryGetValue(id,out z))res[id]=z=new Bucket();
            var pair=new Pair(a,b);
            z.size+=pair.size;z.pairs.Add(pair);
        }
        return res;
    }
    sealed class Split {
        public int[] start;
        public ulong[] code;
        public Split(Bin b,int mod){
            start=new int[mod+1];code=new ulong[b.items.Count];
            foreach(var v in b.items)start[(int)v.hash&(mod-1)]++;
            for(int i=1;i<=mod;i++)start[i]+=start[i-1];
            foreach(var v in b.items)code[--start[(int)v.hash&(mod-1)]]=v.hash;
        }
    }
    class Join {
        public Split x,y;
        public Join(Pair p,int mod){
            x=new Split(p.a,mod);y=new Split(p.b,mod);

        }
    }
    bool Recover(Bucket a,Bucket b,int[] order,ulong key,ulong uh,ulong vh){
        foreach(var z in a.pairs) {
            var index=new Dictionary<ulong,ulong>();
            foreach(var i in z.a.items)index[i.hash]=i.mask;
            foreach(var j in z.b.items){
                ulong im;
                if(!index.TryGetValue(goal-key-j.hash,out im))continue;
                foreach(var pair in b.pairs){
                    int u=pair.a.items.FindIndex(v=>v.hash==uh);
                    int vj=pair.b.items.FindIndex(v=>v.hash==vh);
                    if(u<0 || vj<0)continue;
                    var result=new ulong[4];
                    result[order[0]]=im;result[order[1]]=j.mask;
                    result[order[2]]=pair.a.items[u].mask;result[order[3]]=pair.b.items[vj].mask;
                    Console.WriteLine("hit "+string.Join(" ",result));return true;
                }
            }
        }
        throw new Exception("recovery failed");
    }
    ulong[] table=new ulong[0];
    bool Match(Bucket a,Bucket b,int[] order,long limit){
        if(a.size>b.size)return Match(b,a,new int[]{order[2],order[3],order[0],order[1]},limit);
        int bits=0;
        while((a.size>>bits)>64000 && bits<18)bits++;
        int mod=1<<bits;
        var L=a.pairs.Select(v=>new Join(v,mod)).ToArray();
        var R=b.pairs.Select(v=>new Join(v,mod)).ToArray();
        int size=128;
        while(size<4*(a.size>>bits))size*=2;
        int mask=size-1;
        if(table.Length<size)table=new ulong[size];
        for(int t=0;t<mod;t++){
            Array.Clear(table,0,size);
            bool zero=false;
            int free=size;
            foreach(var z in L){
                var X=z.x.code;var Y=z.y.code;var xs=z.x.start;var ys=z.y.start;
                for(int i=0;i<mod;i++){
                    int j=((int)goal-t-i)&(mod-1),end=ys[j+1];
                    for(int u=xs[i];u<xs[i+1];u++){
                        ulong v=goal-X[u];
                        for(int k=ys[j];k<end;k++){
                            ulong key=v-Y[k];
                            if(key==0){zero=true;continue;}
                            int h=(int)(key>>bits)&mask;
                            while(table[h]!=0 && table[h]!=key)h=(h+1)&mask;
                            if(table[h]==0 && --free==0)throw new Exception("partition too dense");
                            table[h]=key;
                        }
                    }
                }
            }
            foreach(var z in R){
                var X=z.x.code;var Y=z.y.code;var xs=z.x.start;var ys=z.y.start;
                for(int i=0;i<mod;i++){
                    int j=(t-i)&(mod-1),end=ys[j+1];
                    for(int u=xs[i];u<xs[i+1];u++){
                        ulong v=X[u];
                        for(int k=ys[j];k<end;k++){
                            ulong key=v+Y[k];
                            int h=(int)(key>>bits)&mask;
                            while(table[h]!=0 && table[h]!=key)h=(h+1)&mask;
                            if(key==0?!zero:table[h]==0)continue;
                            return Recover(a,b,order,key,v,Y[k]);
                        }
                    }
                }
            }
        }
        return false;
    }
    // Columns 1..B are interchangeable for the two projection sums.
    // Generate each multiset once and expand its distinct permutations.
    int A,B,hn,jn,M,cap;
    int[] cm,cx,cols,tot;
    ulong[] cmask;
    ulong[,] val;
    ulong[,,,] cross;
    HashSet<long>[] allowed;
    Random rng;
    class Family {
        public long n;
        public List<int[]> patterns=new List<int[]>();
        public List<long> end=new List<long>();
    }
    Dictionary<long,Family> families;
    void Columns(int i,int lo,int need,int x,long ways,int repeat){
        if(i>B){
            if(need!=0)return;
            int y=0;
            for(int j=0;j<=A;j++){
                int t=tot[j];
                y+=(j==0?1:hn)*t*(t-1);
            }
            long key=Key(x,y);
            if(!allowed[slot].Contains(key))return;
            Family fam;
            if(!families.TryGetValue(key,out fam))families[key]=fam=new Family();
            fam.patterns.Add((int[])cols.Clone());
            fam.n+=ways;fam.end.Add(fam.n);
            return;
        }
        for(int z=lo;z<M;z++){
            int rem=need-cm[z]*jn;
            if(rem<0 || rem>(B-i)*r*jn || x+jn*cx[z]>lowerX)continue;
            int rep=i>1 && z==lo?repeat+1:1;
            cols[i]=z;
            for(int l=0;l<=A;l++)tot[l]+=jn*((z>>l)&1);
            Columns(i+1,z,rem,x+jn*cx[z],ways*i/rep,rep);
            for(int l=0;l<=A;l++)tot[l]-=jn*((z>>l)&1);
        }
    }
    int anchor=-1;
    bool IsCanonical(int[] wds){
        int rows=(1<<A)-1;
        for(int h=0;h<A;h++){
            int v=wds[0]>>1;
            int z=((v<<h)|(v>>(A-h)))&rows;
            if(z<v)return false;
            if(z>v)continue;
            for(int m=0;m<B;m++){
                if(m==0 && h==0)continue;
                for(int i=1;i<=B;i++){
                    int j=i+m;
                    if(j>B)j-=B;
                    v=wds[j]>>1;
                    z=((((v<<h)|(v>>(A-h)))&rows)<<1)+(wds[j]&1);
                    if(z<wds[i])return false;
                    if(z>wds[i])break;
                }
            }
        }
        return true;
    }
    void Emit(Bin bin,int[] wds){
        if(slot==anchor && !IsCanonical(wds))return;
        ulong hash=0,mask=0;
        for(int i=0;i<=B;i++){
            int z=wds[i];
            mask|=cmask[z]<<i;
            hash+=val[i,z];
            for(int j=0;j<i;j++)hash+=cross[i,z,j,wds[j]];
        }
        if(bin.keys.Add(hash))bin.items.Add(new Item(mask,hash));
    }
    void Permute(Bin bin,int[] wds,int start){
        if(start==B){Emit(bin,wds);return;}
        ulong seen=0;
        for(int j=start;j<=B;j++){
            int v=wds[j];
            if((seen&(1UL<<v))!=0)continue;
            seen|=1UL<<v;
            wds[j]=wds[start];wds[start]=v;
            Permute(bin,wds,start+1);
            wds[start]=wds[j];wds[j]=v;
        }
    }
    void BuildColumns(){
        hn=(r-1)/A;jn=(p-1)/B;
        if(A>5 || B>16 || (A+1)*(B+1)!=d)throw new ArgumentException();
        M=1<<(A+1);
        cols=new int[B+1];tot=new int[A+1];
        cm=new int[M];cx=new int[M];cmask=new ulong[M];
        val=new ulong[B+1,M];cross=new ulong[B+1,M,B+1,M];
        for(int z=0;z<M;z++){
            for(int i=0;i<=A;i++)if(((z>>i)&1)!=0){
                cm[z]+=(i==0?1:hn);cmask[z]|=1UL<<(i*(B+1));
            }
            cx[z]=cm[z]*(cm[z]-1);
        }
        for(int i=0;i<=B;i++)for(int z=0;z<M;z++)
            for(int l=0;l<=A;l++)if(((z>>l)&1)!=0){
                int u=l*(B+1)+i;
                for(int h=0;h<=l;h++)if(((z>>h)&1)!=0)val[i,z]+=H[u,h*(B+1)+i];
                for(int j=0;j<i;j++)for(int v=0;v<M;v++)
                    for(int h=0;h<=A;h++)if(((v>>h)&1)!=0)cross[i,z,j,v]+=H[u,h*(B+1)+j];
            }
    }
    void Generate(){
        families=new Dictionary<long,Family>();
        for(int z=0;z<M;z++){
            if(cm[z]>k[slot] || (k[slot]-cm[z])%jn!=0)continue;
            cols[0]=z;
            for(int j=0;j<=A;j++)tot[j]=(z>>j)&1;
            Columns(1,0,k[slot]-cm[z],cx[z],1,0);
        }
        Console.WriteLine("families {0} {1} {2}",slot,families.Count,families.Values.Sum(f=>f.n));
        foreach(var pair in families){
            long key=pair.Key;
            Family f=pair.Value;
            Bin bin=new Bin{x=(int)(key>>32),y=(int)key,id=bins.Count};
            bins[key]=bin;
            count+=f.n;
            if(f.n<=cap){
                foreach(var row in f.patterns)Permute(bin,row,1);
            }else{
                for(int j=0;j<cap;j++){
                    long q=(long)(rng.NextDouble()*f.n)+1;
                    int idx=f.end.BinarySearch(q);
                    if(idx<0)idx=~idx;
                    int[] row=f.patterns[idx];
                    for(int i=B;i>1;i--){
                        int v=rng.Next(1,i+1);
                        int t=row[i];row[i]=row[v];row[v]=t;
                    }
                    Emit(bin,row);
                }
            }
            bin.keys=null;
        }
    }

    void Run(string path,long limit){
        using(var f=new BinaryReader(File.OpenRead(path))){
            d=f.ReadInt32();r=f.ReadInt32();p=f.ReadInt32();g=f.ReadInt32();
            k=Enumerable.Range(0,4).Select(i=>f.ReadInt32()).ToArray();
            lambda=k.Sum()-g;goal=f.ReadUInt64();
            w=Enumerable.Range(0,d).Select(i=>f.ReadInt32()).ToArray();
            X=new int[d,d];Y=new int[d,d];H=new ulong[d,d];
            for(int i=0;i<d;i++)for(int j=0;j<d;j++){
                X[i,j]=f.ReadInt32();Y[i,j]=f.ReadInt32();H[i,j]=f.ReadUInt64();
            }
            if(f.BaseStream.Position<f.BaseStream.Length){
                A=f.ReadInt32();B=f.ReadInt32();cap=f.ReadInt32();rng=new Random(f.ReadInt32());
                allowed=new HashSet<long>[4];
                for(int i=0;i<4;i++){
                    int size=f.ReadInt32();allowed[i]=new HashSet<long>();
                    for(int j=0;j<size;j++)allowed[i].Add(Key(f.ReadInt32(),f.ReadInt32()));
                }
                if(f.BaseStream.Position<f.BaseStream.Length)anchor=f.ReadInt32();
                BuildColumns();
            }
        }
        if(d>63)throw new Exception();
        for(int i=0;i<64;i++)pos[((1UL<<i)*0x03f79d71b4cb0a89UL)>>58]=i;
        ix=Enumerable.Range(0,d).OrderByDescending(i=>w[i]).ToArray();
        total=new int[d+1];feasible=new bool[d+1,r*p+1];feasible[d,0]=true;
        for(int i=d-1;i>=0;i--){
            int m=w[ix[i]];total[i]=m+total[i+1];
            for(int j=0;j<=total[i];j++)feasible[i,j]=feasible[i+1,j]||(j>=m && feasible[i+1,j-m]);
        }
        for(slot=0;slot<4;slot++){
            bins=new Dictionary<long,Bin>();count=0;
            int t=k[slot];
            lowerX=(t*t+(p-1)*g)/p-t;
            lowerY=(t*t+(r-1)*g)/r-t;
            if(A>0)Generate();else Visit(0,t,0,0,0,0);
            lists[slot]=bins.Values.ToList();
            foreach(var b in lists[slot])b.keys=null;
            Console.WriteLine("catalog {0} {1} {2} {3}",slot,count,bins.Count,lists[slot].Sum(b=>b.items.Count));
        }
        long best=long.MaxValue;
        int[] order=null;
        List<Tuple<Bucket,Bucket>> jobs=null;
        for(int i=1;i<=3;i++){
            int j=i==1?2:1,l=6-i-j;
            var x=Pairs(0,i,false);var y=Pairs(j,l,true);
            var common=x.Keys.Intersect(y.Keys).Select(t=>Tuple.Create(x[t],y[t])).ToList();
            long cost=common.Sum(z=>z.Item1.size+z.Item2.size);
            Console.WriteLine("plan {0} {1} {2}",i,common.Count,cost);
            if(cost<best){best=cost;order=new[]{0,i,j,l};jobs=common;}
        }
        long used=0;
        foreach(var z in jobs.OrderByDescending(v=>Math.Min(v.Item1.size,v.Item2.size))){
            long cost=z.Item1.size+z.Item2.size;
            if(cost>limit-used)continue;
            used+=cost;
            if(Match(z.Item1,z.Item2,order,limit))return;
        }
        Console.WriteLine("checked {0} {1}",used,best);
    }
    static void Main(string[] args){new ProductPairs().Run(args[0],long.Parse(args[1]));}
}

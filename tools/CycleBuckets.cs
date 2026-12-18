// Enumerate fixed-weight binary necklaces. For prime p and d=2L
// cyclotomic classes with -1 in class L, test an exact constant PAF.
// The two additive keys are a filter only. Verify every hit separately.
using System;
using System.IO;
using System.Diagnostics;
using System.Threading;
using System.Threading.Tasks;
using System.Collections.Generic;

sealed class GenerateCycles {
    const int width=6, baseSize=1<<width, square=baseSize*baseSize;
    struct Cell {
        public ulong a,b,c,d,e,f;
        public void Plus(Cell x) {
            a+=x.a;b+=x.b;c+=x.c;d+=x.d;e+=x.e;f+=x.f;
        }
        public void Add(int j,int v) {
            ulong u=(ulong)v << (16*(j&3));
            switch(j>>2){
            case 0:a+=u;break;
            case 1:b+=u;break;
            case 2:c+=u;break;
            case 3:d+=u;break;
            case 4:e+=u;break;
            case 5:f+=u;break;
            default:throw new InvalidDataException();
            }
        }
        public void Unpack(int[] x) {
            for(int i=0;i<4;i++){
                x[i]=(ushort)(a>>(i*16));x[i+4]=(ushort)(b>>(i*16));
                x[i+8]=(ushort)(c>>(i*16));x[i+12]=(ushort)(d>>(i*16));
                x[i+16]=(ushort)(e>>(i*16));x[i+20]=(ushort)(f>>(i*16));
            }
        }
    }
    int p,n,L,h,mask,blocks,m,cut,sgn,add,turns;
    ulong full;
    ulong[] lo,hi;
    int[] x=new int[65],y=new int[48],indices=new int[8];
    int[,,] T;
    Cell[] table;
    BinaryWriter writer;
    long examined,accepted,written;
    void Build(){
        table=new Cell[square*blocks*(blocks+1)/2];
        int a=0;
        for(int i=0;i<blocks;i++)for(int j=0;j<=i;j++){
            for(int u=0;u<baseSize;u++)for(int v=0;v<baseSize;v++){
                if(i==j && u!=v)continue;
                Cell z=new Cell();
                for(int l=0;l<width && width*i+l<n;l++)if(((u>>l)&1)!=0)
                    for(int r=0;r<width && width*j+r<n;r++)if(((v>>r)&1)!=0){
                        int s=width*i+l,t=width*j+r;
                        for(int k=0;k<L;k++)z.Add(k,T[k,s,t]+(i==j?0:T[k,t,s]));
                    }
                table[a+baseSize*u+v]=z;
            }
            a+=square;
        }
    }
    void Emit(ulong bits) {
        examined++;
        Cell z=new Cell();
        int pos=0;
        ulong b=bits;
        for(int i=0;i<blocks;i++){
            int u=indices[i]=(int)b&(baseSize-1);
            b>>=width;
            for(int j=0;j<=i;j++){
                z.Plus(table[pos+baseSize*u+indices[j]]);
                pos+=square;
            }
        }
        z.Unpack(y);
        long sum=0,ss=0;
        for(int j=0;j<L;j++){int v=y[j];sum+=v;ss+=(long)v*v;}
        if(sum!=(long)L*m*h-(long)m*(p-m*h)/2)throw new Exception("bad count");
        if((long)L*ss-sum*sum>(long)L*cut)return;
        accepted++;
        for(int j=0;j<L;j++)y[j]=y[j+L]=sgn*(y[j]-m*h+add);
        for(int i=0;i<turns;i++){
            ulong low=0,high=0;
            for(int j=0;j<L;j++){
                ulong v=(ulong)y[L-i+j];
                low+=lo[j]*v;
                high+=hi[j]*v;
            }
            ulong w=((bits<<i)|(bits>>(n-i)))&full;
            writer.Write(w|((low&(ulong)mask)<<n));
            writer.Write(high);
            written++;
        }
    }
    void Visit(int t,int period,int remain,ulong bits) {
        if(t>n){
            if(remain==0 && n%period==0)Emit(bits);
            return;
        }
        int v=x[t-period];
        x[t]=v;
        if(remain>=v && remain-v<=n-t)
            Visit(t+1,period,remain-v,bits|((ulong)v<<(t-1)));
        if(v==0 && remain>0 && remain-1<=n-t){
            x[t]=1;
            Visit(t+1,t,remain-1,bits|(1UL<<(t-1)));
        }
    }
    // Deterministic sampling with replacement, without identifying rotations.
    void Sample(int count,int seed) {
        var order=new int[n];
        for(int i=0;i<n;i++)order[i]=i;
        int size=Math.Min(m,n-m);
        ulong state=(ulong)seed+1;
        for(int j=0;j<count;j++){
            ulong bits=0;
            for(int k=0;k<size;k++){
                state^=state>>12;state^=state<<25;state^=state>>27;
                ulong u=unchecked(state*2685821657736338717UL);
                int r=k+(int)(((u>>32)*(ulong)(n-k))>>32);
                int a=order[r];
                order[r]=order[k];order[k]=a;
                bits|=1UL<<a;
            }
            Emit(size==m?bits:full^bits);
        }
    }
    public void Run(string config,string path,int which){
        int draws=0,seed=0;
        using(var r=new BinaryReader(File.OpenRead(config))){
            p=r.ReadInt32();n=r.ReadInt32();L=n/2;h=(p-1)/n;
            int bits=r.ReadInt32();
            if((h&1)==0 || p>65535 || n>48 || n+bits>64 || n%2!=0 || bits>29)
                throw new InvalidDataException("invalid dimensions");
            mask=(1<<bits)-1;blocks=(n+width-1)/width;full=(1UL<<n)-1;
            int goal=r.ReadInt32();
            for(int j=0;j<4;j++){
                int weight=r.ReadInt32(),bound=r.ReadInt32();
                if(j==which){m=weight;cut=bound;}
            }
            turns=which==3?1:L;sgn=which>=2?-1:1;add=which==0?goal:0;
            lo=new ulong[L];hi=new ulong[L];
            for(int k=0;k<L;k++){lo[k]=r.ReadUInt64();hi[k]=r.ReadUInt64();}
            T=new int[L,n,n];
            for(int k=0;k<L;k++)for(int a=0;a<n;a++)for(int b=0;b<n;b++)T[k,a,b]=r.ReadInt32();
            if(r.BaseStream.Position<r.BaseStream.Length){
                seed=r.ReadInt32()+which;
                for(int j=0;j<4;j++){
                    int c=r.ReadInt32();
                    if(j==which)draws=c;
                }
            }
        }
        var sw=Stopwatch.StartNew();
        Build();
        using(writer=new BinaryWriter(new BufferedStream(File.Create(path+".part"),1<<20))) {
            if(draws==0)Visit(1,1,m,0);
            else Sample(draws,seed);
        }
        File.Move(path+".part",path);
        Console.WriteLine("built {0} {1} {2} {3} {4:F3}",which,examined,accepted,written,sw.Elapsed.TotalSeconds);
    }
}
sealed class CycleMatch {
    const int Radix=512;
    sealed class Catalog {
        public int[] start;
        public ulong[] code;
        public Catalog(string path,int n,int count){
            long size=new FileInfo(path).Length;
            if(size%16!=0||size>16L*int.MaxValue)throw new Exception("bad file size");
            start=new int[count+1];
            code=new ulong[size/16];
            using(var s=new FileStream(path,FileMode.Open,FileAccess.Read,FileShare.Read,1<<20,FileOptions.SequentialScan)){
                var raw=new byte[1<<20];
                var words=new ulong[raw.Length/8];
                for(int run=0;run<2;run++){
                    s.Position=0;
                    int m=0;
                    while((m=s.Read(raw,0,raw.Length))>0) {
                        if(m%16!=0)throw new InvalidDataException("partial record");
                        Buffer.BlockCopy(raw,0,words,0,m);
                        for(int j=0;j<m/8;j+=2){
                            int k=(int)(words[j]>>n);
                            if(run==0)start[k+1]++;
                            else code[--start[k+1]]=words[j+1];
                        }
                    }
                    if(run==0)for(int i=1;i<=count;i++)start[i]+=start[i-1];
                }
            }
            for(int i=0;i<count;i++)start[i]=start[i+1];
            start[count]=code.Length;
            if(start[0]!=0)throw new InvalidDataException("bad offsets");
        }
    }
    sealed class Slice {
        public ulong[] store;
        public int[] bound=new int[Radix];
        public int stride;
        public Slice(long n){
            stride=(int)(n*1.15/Radix)+1024;
            store=new ulong[Radix*stride];
        }
        public long Compute(Catalog a,Catalog b,int target,int first,int end,int mask){
            for(int j=0;j<Radix;j++)bound[j]=j*stride;
            var ai=a.start;var bi=b.start;var av=a.code;var bv=b.code;
            for(int x=first;x<end;x++){
                int y=(target-x)&mask;
                int start=bi[y],finish=bi[y+1];
                for(int i=ai[x];i<ai[x+1];i++){
                    ulong u=av[i];
                    for(int j=start;j<finish;j++){
                        ulong s=u+bv[j];
                        int k=(int)s&(Radix-1);
                        store[bound[k]++]=s;
                    }
                }
            }
            long count=0;
            for(int j=0;j<Radix;j++){
                if(bound[j]>(j+1)*stride)throw new Exception("bucket overflow");
                count+=bound[j]-j*stride;
            }
            return count;
        }
    }
    sealed class Table {
        ulong[] data=new ulong[1024];
        public void Match(Slice[] l,Slice[] r,int tag,List<ulong> matches) {
            int n=0;
            foreach(Slice s in l)n+=s.bound[tag]-tag*s.stride;
            int size=64,shift=58;
            while(size<3*n){size*=2;shift--;}
            if(data.Length<size)data=new ulong[size];else Array.Clear(data,0,size);
            int mask=size-1;
            bool zero=false;
            foreach(Slice s in l){
                int end=s.bound[tag];
                for(int i=tag*s.stride;i<end;i++){
                    ulong key=s.store[i];
                    if(key==0){zero=true;continue;}
                    int pos=(int)((key*0x9e3779b97f4a7c15UL)>>shift);
                    while(data[pos]!=0 && data[pos]!=key)pos=(pos+1)&mask;
                    data[pos]=key;
                }
            }
            foreach(Slice s in r){
                int end=s.bound[tag];
                for(int i=tag*s.stride;i<end;i++){
                    ulong key=s.store[i];
                    if(key==0){if(zero)matches.Add(key);continue;}
                    int pos=(int)((key*0x9e3779b97f4a7c15UL)>>shift);
                    while(data[pos]!=0){
                        if(data[pos]==key){matches.Add(key);break;}
                        pos=(pos+1)&mask;
                    }
                }
            }
        }
    }
    static void Recover(Catalog a,Catalog b,int mask,int target,HashSet<ulong> keys,int first){
        for(int x=0;x<=mask;x++){
            int y=(target-x)&mask;
            for(int i=a.start[x];i<a.start[x+1];i++)
                for(int j=b.start[y];j<b.start[y+1];j++){
                    ulong key=a.code[i]+b.code[j];
                    if(keys.Contains(key))
                        Console.WriteLine("pair {0} {1} {2} {3} {4} {5}",key,first,x,a.code[i],y,b.code[j]);
                }
        }
    }
    public void Run(string[] args){
        var sw=Stopwatch.StartNew();
        string root=args[1];
        int workers=int.Parse(args[2]),begin=int.Parse(args[3]),end=int.Parse(args[4]);
        int n,bits;
        using(var q=new BinaryReader(File.OpenRead(Path.Combine(root,"config.bin")))){
            q.ReadInt32();n=q.ReadInt32();bits=q.ReadInt32();
        }
        int bins=1<<bits,mask=bins-1;
        if(begin<0||end>bins||begin>=end||workers<1||workers>8)throw new ArgumentOutOfRangeException();
        var a=new Catalog[4];
        for(int i=0;i<4;i++)a[i]=new Catalog(Path.Combine(root,i+".bin"),n,bins);
        var l=new Slice[workers];var r=new Slice[workers];
        var tables=new Table[workers];
        var found=new List<ulong>[workers];
        for(int j=0;j<workers;j++){
            l[j]=new Slice((long)a[0].code.Length*a[1].code.Length/bins/workers);
            r[j]=new Slice((long)a[2].code.Length*a[3].code.Length/bins/workers);
            tables[j]=new Table();found[j]=new List<ulong>();
        }
        var opt=new ParallelOptions{MaxDegreeOfParallelism=workers};
        Console.WriteLine("loaded {0:F3} {1}",sw.Elapsed.TotalSeconds,GC.GetTotalMemory(false));
        Console.Out.Flush();
        long totalLeft=0,totalRight=0;
        double start=sw.Elapsed.TotalSeconds;
        for(int h=begin;h<end;h++){
            int target=(h*7907+17)&mask;
            long left=0,right=0;
            Parallel.For(0,workers,opt,delegate(int j){
                int x=bins*j/workers,y=bins*(j+1)/workers;
                Interlocked.Add(ref left,l[j].Compute(a[0],a[1],target,x,y,mask));
                Interlocked.Add(ref right,r[j].Compute(a[2],a[3],target,x,y,mask));
            });
            int next=-1;
            Parallel.For(0,workers,opt,delegate(int j){
                found[j].Clear();
                int pos;
                while((pos=Interlocked.Increment(ref next))<Radix)tables[j].Match(l,r,pos,found[j]);
            });
            totalLeft+=left;totalRight+=right;
            var matches=new HashSet<ulong>();
            for(int j=0;j<workers;j++)matches.UnionWith(found[j]);
            bool collision=matches.Count!=0;
            if(collision){
                Recover(a[0],a[1],mask,target,matches,0);
                Recover(a[2],a[3],mask,target,matches,2);
            }
            if(collision||h+1==end||(h+1-begin)%16==0){
                Console.WriteLine("progress {0} {1} {2} {3:F4}",h+1,totalLeft,totalRight,sw.Elapsed.TotalSeconds-start);
                Console.Out.Flush();
            }
            if(collision)return;
        }
    }
}
class CycleBuckets {
    static void Main(string[] args){
        if(args[0]=="gen")new GenerateCycles().Run(args[1],args[2],int.Parse(args[3]));
        else if(args[0]=="scan")new CycleMatch().Run(args);
        else throw new ArgumentException();
    }
}

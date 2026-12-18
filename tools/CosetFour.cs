// Match packed mod-128 correlation vectors. Each byte has a guard bit.
// Input consists of 4 sets, their signed sum is required to be zero.
// Coordinates 0 and 1 are extra linear combinations for inexpensive bucketing.
using System;
using System.IO;
using System.Collections.Generic;

class CosetFour {
    const ulong Mask=0x7f7f7f7f7f7f7f7fUL;
    const ulong Guard=0x8080808080808080UL;
    struct Key {
        public ulong a,b;
        public int m;
        public Key(ulong A,ulong B,int M) {a=A;b=B;m=M;}
    }
    static int bits,buckets,filter;
    static Key[][] Read(BinaryReader reader) {
        int n=reader.ReadInt32();
        List<Key>[] temp=new List<Key>[buckets];
        for(int j=0;j<buckets;j++) temp[j]=new List<Key>();
        for(int i=0;i<n;i++) {
            ulong a=reader.ReadUInt64(),b=reader.ReadUInt64();
            int m=reader.ReadInt32();
            int j=(int)(a&127)+((int)((a>>8)&127)<<7);
            temp[j&filter].Add(new Key(a,b,m));
        }
        Key[][] data=new Key[buckets][];
        for(int j=0;j<buckets;j++) data[j]=temp[j].ToArray();
        return data;
    }
    static int Minus(int goal,int j) {
        return (((goal-j)&127) | (((goal&~127)-(j&~127))&~127)) & filter;
    }
    static long Count(Key[][] a, Key[][] b, int goal) {
        long n=0;
        for(int j=0;j<buckets;j++) n+=(long)a[j].Length*b[Minus(goal,j)].Length;
        return n;
    }
    static ulong[] keys, extra;
    static int[] v1,v2;
    static int mask,shift;
    static void Prepare(long n) {
        if(n>5500000) throw new Exception("use more bucket bits");
        int size=8;
        shift=61;
        while(size<n*2) {size*=2;shift--;}
        mask=size-1;
        if(keys==null||keys.Length<size){
            keys=new ulong[size]; extra=new ulong[size];
            v1=new int[size]; v2=new int[size];
        }
        Array.Clear(keys,0,size);
    }
    static int Hash(ulong a,ulong b) {
        return (int)(((a ^ b*0x94d049bb133111ebUL)*0x9e3779b97f4a7c15UL)>>shift);
    }
    static void Insert(Key[][] a,Key[][] b,int goal) {
        for(int i=0;i<buckets;i++){
            var y=b[Minus(goal,i)];
            foreach(var u in a[i]) foreach(var v in y) {
                ulong k=((u.a+v.a)&Mask)|Guard;
                ulong l=(u.b+v.b)&Mask;
                int p=Hash(k,l);
                while(keys[p]!=0 && (keys[p]!=k || extra[p]!=l)) p=(p+1)&mask;
                keys[p]=k;extra[p]=l;v1[p]=u.m;v2[p]=v.m;
            }
        }
    }
    static bool Find(Key[][] c,Key[][] d,int goal,bool rev) {
        for(int i=0;i<buckets;i++){
            var y=d[Minus(goal,i)];
            foreach(var u in c[i]) foreach(var v in y) {
                ulong k=(Guard-((u.a+v.a)&Mask))|Guard;
                ulong l=(Guard-((u.b+v.b)&Mask))&Mask;
                int p=Hash(k,l);
                while(keys[p]!=0) {
                    if(keys[p]==k && extra[p]==l) {
                        int[] sol=rev ? new int[]{u.m,v.m,v1[p],v2[p]} : new int[]{v1[p],v2[p],u.m,v.m};
                        Console.WriteLine("found "+String.Join(" ",sol));
                        return true;
                    }
                    p=(p+1)&mask;
                }
            }
        }
        return false;
    }
    public static void Main(string[] args) {
        try { Run(args); }
        catch(Exception e) {
            Console.Error.WriteLine(e.GetType().Name);
            Console.Error.WriteLine(e.Message);
            Console.Error.WriteLine(e.StackTrace);
            Environment.ExitCode=1;
        }
    }
    static void Run(string[] args) {
        bits=int.Parse(args[0]);
        buckets=1<<bits;
        filter=buckets-1;
        var r=new BinaryReader(new BufferedStream(Console.OpenStandardInput(),1<<18));
        var a=Read(r);var b=Read(r);var c=Read(r);var d=Read(r);
        long work=0;
        int start=int.Parse(args[1]), end=int.Parse(args[2]);
        int chunk=args.Length==4 ? int.Parse(args[3]) : 0;
        for(int i=start;i<end;i++){
            if(chunk>0 && i!=start && (i-start)%chunk==0) {
                Console.WriteLine("chunk "+i+" "+work);
                Console.Out.Flush();
                work=0;
            }
            int goal=(i*7907)&filter,other=Minus(0,goal);
            long m=Count(a,b,goal),n=Count(c,d,other);
            if(m==0||n==0) continue;
            work+=m+n;
            bool rev=m>n;
            Prepare(rev?n:m);
            Insert(rev?c:a,rev?d:b,rev?other:goal);
            if(Find(rev?a:c,rev?b:d,rev?goal:other,rev)) return;
        }
        Console.WriteLine("empty "+work);
    }
}

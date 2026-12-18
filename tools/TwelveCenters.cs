// Four exact layers of central sign choices, filtered by two additive hashes.
// There are independent signs on the four odd (cross) components.
using System;
using System.IO;

public class TwelveCenters {
    struct Entry {
        public ulong key, cross;
        public Entry(ulong k, ulong b) {key=k;cross=b;}
    }
    static int[] head=new int[8],next,idx;
    static ulong[] data;
    static int shift;
    static void Prepare(int size) {
        shift=61;
        int cap=8;
        while(cap<2*size){cap*=2;shift--;}
        if(next==null || head.Length<cap) {
            head=new int[cap];
            next=new int[cap/2+1];
            idx=new int[cap/2+1];
            data=new ulong[cap/2+1];
        } else Array.Clear(head,0,cap);
    }
    static int Bucket(ulong x) {return (int)((x*0x9e3779b97f4a7c15UL)>>shift);}
    static long pairs,primary;
    static void Run(Entry[][] arr, ulong goal,int task) {
        int[] p={0,1,2,3};
        for(int i=1;i<4;i++)
            for(int j=i;j>0 && arr[p[j]].Length<arr[p[j-1]].Length;j--){
                int tmp=p[j];p[j]=p[j-1];p[j-1]=tmp;
            }
        int a=p[0],b=p[3],c=p[1],d=p[2];
        if(arr[a].Length*arr[b].Length>arr[c].Length*arr[d].Length){
            a=p[1];b=p[2];c=p[0];d=p[3];
        }
        var u=arr[a];var v=arr[b];var w=arr[c];var z=arr[d];
        int size=u.Length*v.Length;
        if(size==0)return;
        Prepare(size);
        pairs+=size+w.Length*z.Length;
        int n=0;
        for(int i=0;i<u.Length;i++)for(int j=0;j<v.Length;j++){
            ulong k=u[i].key+v[j].key;
            int slot=Bucket(k);
            n++;next[n]=head[slot];head[slot]=n;
            data[n]=k;idx[n]=(i<<16)|j;
        }
        for(int r=0;r<w.Length;r++)for(int t=0;t<z.Length;t++) {
            ulong k=goal-w[r].key-z[t].key;
            for(int f=head[Bucket(k)];f!=0;f=next[f]){
                if(data[f]!=k)continue;
                primary++;
                int i=idx[f]>>16,j=idx[f]&65535;
                ulong x=u[i].cross,y=v[j].cross,h=w[r].cross,l=z[t].cross;
                if(x+y!=h+l && x+y!=h-l && x+y!=l-h && x+y!=0UL-h-l &&
                   x-y!=h+l && x-y!=h-l && x-y!=l-h && x-y!=0UL-h-l)continue;
                int[] result=new int[4];
                result[a]=i;result[b]=j;result[c]=r;result[d]=t;
                Console.WriteLine("hit "+task+" "+String.Join(" ",result));
            }
        }
    }
    public static void Main(){
        var input=new BinaryReader(new BufferedStream(Console.OpenStandardInput(),65536));
        for(;;){
            int n=input.ReadInt32();
            if(n<0)return;
            ulong goal=input.ReadUInt64();
            var choices=new Entry[n][];
            for(int i=0;i<n;i++){
                var u=new Entry[input.ReadInt32()];
                for(int j=0;j<u.Length;j++)u[j]=new Entry(input.ReadUInt64(),input.ReadUInt64());
                choices[i]=u;
            }
            int m=input.ReadInt32();
            var jobs=new int[m*4];
            for(int k=0;k<m*4;k++)jobs[k]=input.ReadInt32();
            var a=new Entry[4][];
            primary=pairs=0;
            for(int k=0;k<m;k++){
                for(int j=0;j<4;j++)a[j]=choices[jobs[4*k+j]];
                Run(a,goal,k);
            }
            Console.WriteLine("end "+pairs+" "+primary);
            Console.Out.Flush();
        }
    }
}

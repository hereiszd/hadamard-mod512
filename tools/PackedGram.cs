// Verify every off-diagonal Gram entry of a packed sign matrix.
// The last few bits of every row must be zero. Little-endian platforms only.
using System;
using System.IO;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Threading.Tasks;

public static class PackedGram {
    public static void Run(int n, int threads) {
        if (n<2 || threads<1 || !BitConverter.IsLittleEndian)
            throw new ArgumentException("bad order, thread count or platform");
        int bytes=(n+7)/8;
        int length=(bytes+7)/8;
        ulong[] matrix=new ulong[checked(n*length)];
        var stream=new BufferedStream(Console.OpenStandardInput(),1<<20);
        for(int i=0;i<n;i++) {
            var row=MemoryMarshal.AsBytes(matrix.AsSpan(i*length,length));
            stream.ReadExactly(row.Slice(0,bytes));
            if ((n&7)!=0 && (row[bytes-1]>>(n&7))!=0)
                throw new Exception("row has nonzero padding");
        }
        if (stream.ReadByte()!=-1)throw new Exception("wrong length");
        long[] hist=new long[n+1];
        const int block=96;
        int blocks=(n+block-1)/block;
        Parallel.For(0,blocks,new ParallelOptions {MaxDegreeOfParallelism=threads},b=>{
            var counts=new long[n+1];
            for(int a=0;a<=b;a++) {
                int end=Math.Min(n,(b+1)*block);
                for(int i=b*block;i<end;i++){
                    int s=i*length, stop=Math.Min(i,(a+1)*block);
                    for(int j=a*block;j<stop;j++){
                        int t=j*length,dist=0,k=0;
                        for(;k+3<length;k+=4){
                            dist+=BitOperations.PopCount(matrix[s+k]^matrix[t+k])
                                + BitOperations.PopCount(matrix[s+k+1]^matrix[t+k+1])
                                + BitOperations.PopCount(matrix[s+k+2]^matrix[t+k+2])
                                + BitOperations.PopCount(matrix[s+k+3]^matrix[t+k+3]);
                        }
                        for(;k<length;k++)
                            dist+=BitOperations.PopCount(matrix[s+k]^matrix[t+k]);
                        counts[dist]++;
                    }
                }
            }
            lock(hist){for(int i=0;i<=n;i++)hist[i]+=counts[i];}
        });
        for(int i=n;i>=0;i--)if(hist[i]!=0)Console.WriteLine((n-2*i)+" "+hist[i]);
    }
}

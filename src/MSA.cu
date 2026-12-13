/**
 * MSA.cu
 *
 * Aligned-sequence device arrays and distance construction. Allocates 4-bit
 * compressed MSA, seq lengths; computes pairwise distances on GPU (uncorrected,
 * Jukes-Cantor, Tajima-Nei, K2P, Tamura, Jin-Nei, and fixed-model GTR maximum
 * likelihood via MSADistConstructionGTRRows, batched over rows) from
 * compressed columns.
 */

#include "mash_placement.cuh"
#include "gtr_distance.hpp"

#include <stdio.h>
#include <queue>
#include <thrust/sort.h>
#include <thrust/scan.h>
#include <thrust/binary_search.h>
#include <thrust/host_vector.h>
#include <thrust/device_vector.h>
#include <chrono>
#include <iostream>
#include <cub/cub.cuh>

void MashPlacement::MSADeviceArrays::allocateDeviceArrays(uint64_t ** h_compressedSeqs, uint64_t * h_seqLengths, size_t num, Param& params)
{
    cudaError_t err;

    numSequences = int(num);
    seqLen = h_seqLengths[0];
    gtrCacheFirst = -1;  // the GTR row cache belongs to the previous alignment
    gtrCacheRows = 0;
    // Allocate memory
    err = cudaMalloc(&d_seqLengths, 1ll*numSequences*sizeof(uint64_t));
    if (err != cudaSuccess)
    {
        fprintf(stderr, "Gpu_ERROR: cudaMalloc failed!\n");
        exit(1);
    }

    /* Flatten data */
    uint64_t flatStringLength=0;
    for (size_t i =0; i<numSequences; i++) flatStringLength+= params.isProtein ? (h_seqLengths[i]+7)/8 : (h_seqLengths[i]+15)/16;
    uint64_t * h_flattenCompressSeqs = new uint64_t[flatStringLength];
    flatStringLength=0;
    for (size_t i =0; i<numSequences; i++) 
    {
        uint64_t flatStringLengthLocal = params.isProtein ? (h_seqLengths[i]+7)/8 : (h_seqLengths[i]+15)/16;
        flatStringLength+=flatStringLengthLocal;
        for (size_t j=0; j<flatStringLengthLocal;j++)  
        {
            h_flattenCompressSeqs[j] = h_compressedSeqs[i][j];
            // if (i==9) printf("%u\n",h_flattenCompressSeqs[j]); 
        }
        h_flattenCompressSeqs += flatStringLengthLocal;
    }
    h_flattenCompressSeqs -= flatStringLength;


    err = cudaMalloc(&d_compressedSeqs, 1ll*flatStringLength*sizeof(uint64_t));
    if (err != cudaSuccess)
    {
        fprintf(stderr, "Gpu_ERROR: cudaMalloc failed!\n");
        exit(1);
    }


    // Transfer data

    err = cudaMemcpy(d_seqLengths, h_seqLengths, 1ll*numSequences*sizeof(uint64_t), cudaMemcpyHostToDevice);
    if (err != cudaSuccess) 
    {
        fprintf(stderr, "Gpu_ERROR: cudaMemCpy failed!\n");
        exit(1);
    }

    err = cudaMemcpy(d_compressedSeqs, h_flattenCompressSeqs, 1ll*flatStringLength*sizeof(uint64_t), cudaMemcpyHostToDevice);
    if (err != cudaSuccess) 
    {
        fprintf(stderr, "Gpu_ERROR: cudaMemCpy failed!\n");
        exit(1);
    }

    cudaDeviceSynchronize();
}

void MashPlacement::MSADeviceArrays::deallocateDeviceArrays(){
    cudaFree(d_compressedSeqs);
    cudaFree(d_seqLengths);
    cudaFree(d_gtrRowCache);
    d_gtrRowCache = nullptr;
    gtrRowCacheCapacity = 0;
    gtrCacheFirst = -1;
    gtrCacheRows = 0;
    // cudaFree(d_hashList);
    // cudaFree(d_mashDist);
}

#define DIST_UNCORRECTED 1
#define DIST_JUKESCANTOR 2
#define DIST_TAJIMANEI 3
#define DIST_KIMURA2P 4
#define DIST_TAMURA 5
#define DIST_JINNEI 6
#define DIST_GTR 7

/** Count useful (non-gap) sites and matches between two compressed rows; DNA 4-bit. */
__device__ void calculateParams(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int & useful, int & match){
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;
    for(int i=0;i<compLen;i++){
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et<4||ec<4) useful++;
            if(et<4&&et==ec) match++;
        }
    }
}

/** Parallel count useful/matches over compressed rows; supports DNA (4-bit) and protein (8-bit). */
__device__ void calculateParamsParallel(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int & useful, int & match, bool isProtein){
    int tx=threadIdx.x, bs=blockDim.x, bx=blockIdx.x;
    int compLen=isProtein ? (seqLen+7)/8 : (seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;

    // create a shared memory array to store results
    __shared__ int sharedUseful[1024];
    __shared__ int sharedMatch[1024];
    sharedUseful[tx] = 0;
    sharedMatch[tx] = 0;

    if (tx >= compLen) {
        return; // If thread index is out of bounds, exit early
    }
    for (int i=tx; i<compLen; i+=1024) {
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        if (isProtein) {
            for(int j=0;j<8&&i*8+j<seqLen;j++){
                int et=(vt>>(j*8))&255, ec=(vc>>(j*8))&255;
                if(et<20||ec<20) sharedUseful[tx]++;
                if(et<20&&et==ec) sharedMatch[tx]++;
            }
        } else {
            for(int j=0;j<16&&i*16+j<seqLen;j++){
                int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
                if(et<4||ec<4) sharedUseful[tx]++;
                if(et<4&&et==ec) sharedMatch[tx]++;
            }
        }
    }
    __syncthreads();

    // reduce the results in shared memory
    for (int stride = bs / 2; stride > 0; stride /= 2) {
        if (tx < stride) {
            sharedUseful[tx] += sharedUseful[tx + stride];
            sharedMatch[tx] += sharedMatch[tx + stride];
        }
        __syncthreads();
    }

    // write the final results to the first thread
    if (tx == 0) {
        // for (int i=0; i<1024; i+=1) {
        //     if (i > compLen) break;
        //     useful += sharedUseful[i];
        //     match += sharedMatch[i];
        // }
        useful = sharedUseful[0];
        match = sharedMatch[0];
    }
    __syncthreads();

    // for(int i=0;i<compLen;i++){
    //     long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
    //     for(int j=0;j<16&&i*16+j<seqLen;j++){
    //         int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
    //         if(et<4||ec<4) useful++;
    //         if(et<4&&et==ec) match++;
    //     }
    // }
}

/** Tajima-Nei: base counts frac[4], pair counts pr[4], total and match. */
__device__ void calculateParams_TJ(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int * frac, int &tot, int &match, int * pr){
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;
    for(int i=0;i<compLen;i++){
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et>=4||ec>=4) continue;
            frac[ec]++, frac[et]++, tot++;
            if(ec>et){
                int temp=ec;
                ec=et,et=temp;
            }
            if(ec==et) match++;
            if(ec==0&&et==2) pr[0]++;
            else if(ec==0&&et==3) pr[1]++;
            else if(ec==1&&et==2) pr[2]++;
            else if(ec==1&&et==3) pr[3]++;
        }
    }
}

/** Parallel Tajima-Nei parameter computation. */
__device__ void calculateParamsParallel_TJ(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int * frac, int &tot, int &match, int * pr){
    int tx=threadIdx.x, bs=blockDim.x, bx=blockIdx.x;
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;

    __shared__ int sharedP0[128];
    __shared__ int sharedP1[128];
    __shared__ int sharedP2[128];
    __shared__ int sharedP3[128];
    __shared__ int sharedFrac0[128];
    __shared__ int sharedFrac1[128];
    __shared__ int sharedFrac2[128];
    __shared__ int sharedFrac3[128];
    __shared__ int sharedMatch[128];
    __shared__ int sharedTotal[128];
    sharedMatch[tx] = 0;
    sharedTotal[tx] = 0;
    sharedP0[tx] = 0;
    sharedP1[tx] = 0;
    sharedP2[tx] = 0;
    sharedP3[tx] = 0;
    sharedFrac0[tx] = 0;
    sharedFrac1[tx] = 0;
    sharedFrac2[tx] = 0;
    sharedFrac3[tx] = 0;

    if (tx >= compLen) {
        return; // If thread index is out of bounds, exit early
    }
    for (int i=tx; i<compLen; i+=128) {
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et>=4||ec>=4) continue;
            if (ec == 0) sharedFrac0[tx]++;
            else if (ec == 1) sharedFrac1[tx]++;
            else if (ec == 2) sharedFrac2[tx]++;
            else if (ec == 3) sharedFrac3[tx]++;
            if (et == 0) sharedFrac0[tx]++;
            else if (et == 1) sharedFrac1[tx]++;
            else if (et == 2) sharedFrac2[tx]++;
            else if (et == 3) sharedFrac3[tx]++;
            sharedTotal[tx]++;
            if(ec>et){
                int temp=ec;
                ec=et,et=temp;
            }
            if(ec==et) sharedMatch[tx]++;
            if(ec==0&&et==2) sharedP0[tx]++;
            else if(ec==0&&et==3) sharedP1[tx]++;
            else if(ec==1&&et==2) sharedP2[tx]++;
            else if(ec==1&&et==3) sharedP3[tx]++;
        }
    }
    __syncthreads();

    // reduction
    if (tx >= 128) {
        return; // If thread index is out of bounds, exit early
    }
    for(int stride=128/2; stride>0; stride/=2){
        if(tx<stride){
            sharedP0[tx] += sharedP0[tx + stride];
            sharedP1[tx] += sharedP1[tx + stride];
            sharedP2[tx] += sharedP2[tx + stride];
            sharedP3[tx] += sharedP3[tx + stride];
            sharedFrac0[tx] += sharedFrac0[tx + stride];
            sharedFrac1[tx] += sharedFrac1[tx + stride];
            sharedFrac2[tx] += sharedFrac2[tx + stride];
            sharedFrac3[tx] += sharedFrac3[tx + stride];
            sharedMatch[tx] += sharedMatch[tx + stride];
            sharedTotal[tx] += sharedTotal[tx + stride];
        }
        __syncthreads();
    }

    

    // write the final results to the first thread
    if (tx == 0) {
        frac[0] = sharedFrac0[0];
        frac[1] = sharedFrac1[0];
        frac[2] = sharedFrac2[0];
        frac[3] = sharedFrac3[0];
        match = sharedMatch[0];
        tot = sharedTotal[0];
        pr[0] = sharedP0[0];
        pr[1] = sharedP1[0];
        pr[2] = sharedP2[0];
        pr[3] = sharedP3[0];
    }
    __syncthreads();
}

/** Kimura 2-parameter: transitions p, transversions q, total. */
__device__ void calculateParams_K2P(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int &p, int &q, int &tot){
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;
    for(int i=0;i<compLen;i++){
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et>=4||ec>=4) continue;
            tot++;
            if(et==ec) continue;
            if(et%2==ec%2) p++;
            else q++;
        }
    }
}

/** Parallel K2P parameter computation. */
__device__ void calculateParamsParallel_K2P(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int &p, int &q, int &tot){
    int tx=threadIdx.x, bs=blockDim.x, bx=blockIdx.x;
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;

    // create a shared memory array to store results
    __shared__ int sharedP[1024];
    __shared__ int sharedQ[1024];
    __shared__ int sharedTot[1024];
    sharedP[tx] = 0;
    sharedQ[tx] = 0;
    sharedTot[tx] = 0;

    if (tx >= compLen) {
        return; // If thread index is out of bounds, exit early
    }
    for (int i=tx; i<compLen; i+=1024) {
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et>=4||ec>=4) continue;
            sharedTot[tx]++;
            if(et==ec) continue;
            if(et%2==ec%2) sharedP[tx]++;
            else sharedQ[tx]++;
        }
    }
    __syncthreads();
    // reduce the results in shared memory
    for (int stride = 1024 / 2; stride > 0; stride /= 2) {
        if (tx < stride) {
            sharedP[tx] += sharedP[tx + stride];
            sharedQ[tx] += sharedQ[tx + stride];
            sharedTot[tx] += sharedTot[tx + stride];
        }
        __syncthreads();
    }
    // write the final results to the first thread
    if (tx == 0) {
        p = sharedP[0];
        q = sharedQ[0];
        tot = sharedTot[0];
    }
    __syncthreads();
}

/** Tamura: p, q, tot, and GC counts gc1, gc2. */
__device__ void calculateParams_TAMURA(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int &p, int &q, int &tot, int &gc1, int &gc2){
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;
    for(int i=0;i<compLen;i++){
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et>=4||ec>=4) continue;
            tot++;
            if(ec==1||ec==2) gc1++;
            if(et==1||et==2) gc2++;
            if(et==ec) continue;
            if(et%2==ec%2) p++;
            else q++;
        }
    }
}

/** Parallel Tamura parameter computation. */
__device__ void calculateParamsParallel_TAMURA(int tarRowId, int curRowId, int seqLen, uint64_t * compressedSeqs, int &p, int &q, int &tot, int &gc1, int &gc2){
    int tx=threadIdx.x, bs=blockDim.x, bx=blockIdx.x;
    int compLen=(seqLen+15)/16;
    long long px=1ll*curRowId*compLen, py=1ll*tarRowId*compLen;

    // create a shared memory array to store results
    __shared__ int sharedP[1024];
    __shared__ int sharedQ[1024];
    __shared__ int sharedTot[1024];
    __shared__ int sharedGC1[1024];
    __shared__ int sharedGC2[1024];
    sharedP[tx] = 0;
    sharedQ[tx] = 0;
    sharedTot[tx] = 0;
    sharedGC1[tx] = 0;
    sharedGC2[tx] = 0;
    if (tx >= compLen) {
        return; // If thread index is out of bounds, exit early
    }
    for (int i=tx; i<compLen; i+=1024) {
        long long vt=compressedSeqs[px+i], vc=compressedSeqs[py+i];
        for(int j=0;j<16&&i*16+j<seqLen;j++){
            int et=(vt>>(j*4))&15, ec=(vc>>(j*4))&15;
            if(et>=4||ec>=4) continue;
            sharedTot[tx]++;
            if(ec==1||ec==2) sharedGC1[tx]++;
            if(et==1||et==2) sharedGC2[tx]++;
            if(et==ec) continue;
            if(et%2==ec%2) sharedP[tx]++;
            else sharedQ[tx]++;
        }
    }
    __syncthreads();
    // reduce the results in shared memory
    for (int stride = 1024 / 2; stride > 0; stride /= 2) {
        if (tx < stride) {
            sharedP[tx] += sharedP[tx + stride];
            sharedQ[tx] += sharedQ[tx + stride];
            sharedTot[tx] += sharedTot[tx + stride];
            sharedGC1[tx] += sharedGC1[tx + stride];
            sharedGC2[tx] += sharedGC2[tx + stride];
        }
        __syncthreads();
    }
    // write the final results to the first thread
    if (tx == 0) {
        p = sharedP[0];
        q = sharedQ[0];
        tot = sharedTot[0];
        gc1 = sharedGC1[0];
        gc2 = sharedGC2[0];
    }
    __syncthreads();

}

/** Build distance row rowId: one block per target row; dispatch by distanceType (uncorrected, JC, TJ, K2P, Tamura, Jin-Nei). */
__global__ void MSADistConstruction(
    int rowId,
    uint64_t * compressedSeqs,
    double * dist,
    int seqLen,
    int numSequences,
    int distanceType,
    bool isProtein
){
    int tx=threadIdx.x, bs=blockDim.x, bx=blockIdx.x;
    int idx=tx+bs*bx;
    // if(idx>=rowId) return;
    for (int blockID = bx; blockID < rowId; blockID += gridDim.x) {
        if (blockID >= rowId) return; // Ensure we don't access out of bounds
        // printf("bx: %d, rowId: %d\n", blockID, rowId);
        if(distanceType==DIST_UNCORRECTED||distanceType==DIST_JUKESCANTOR){
            int useful=0, match=0;
            calculateParamsParallel(rowId, blockID, seqLen, compressedSeqs, useful, match, isProtein);
            // calculateParams(rowId, idx, seqLen, compressedSeqs, useful, match);
            if (tx == 0) {   
                double uncor = (useful > 0) ? (1.0 - double(match) / useful) : 1.0;
                if(distanceType==DIST_UNCORRECTED) dist[blockID]=uncor;
                else {
                    if (isProtein) {
                        double denom = 1.0 - uncor;
                        if (denom <= 1e-6) denom = 1e-6;
                        dist[blockID] = 2.0 * (1.0 / sqrt(denom)) - 1.0;
                    } else {
                        double arg = 1.0 - uncor / 0.75;
                        if (arg <= 1e-6) arg = 1e-6;
                        dist[blockID] = -0.75 * log(arg);
                    }
                }
            }
        }
        else if(distanceType==DIST_TAJIMANEI){
            int frac[4]={},pr[4]={},tot=0,match=0;
            double fr[4]={};
            // calculateParams_TJ(rowId, idx, seqLen, compressedSeqs, frac, tot, match, pr);
            calculateParamsParallel_TJ(rowId, blockID, seqLen, compressedSeqs, frac, tot, match, pr);
            // __syncthreads();
            if (tx == 0) {
                if (tot == 0) {
                    dist[blockID] = 1.0;
                } else {
                    for(int i=0;i<4;i++) fr[i]=double(frac[i])/tot/2.0;
                    double h=0;
                    h+=0.5*pr[0]*fr[0]*fr[2];
                    h+=0.5*pr[1]*fr[0]*fr[3];
                    h+=0.5*pr[2]*fr[1]*fr[2];
                    h+=0.5*pr[3]*fr[1]*fr[3];
                    double D=double(tot-match)/tot;
                    double b=0.5*(1.0-fr[0]*fr[0]-fr[2]*fr[2]+D*D/h);
                    double arg = (b > 1e-9) ? (1.0 - D / b) : 1e-6;
                    if (arg <= 1e-6) arg = 1e-6;
                    dist[blockID]=-b*log(arg);
                }
            }
        }
        else if(distanceType==DIST_KIMURA2P||distanceType==DIST_JINNEI){
            int p=0,q=0,tot=0;
            // calculateParams_K2P(rowId, idx, seqLen, compressedSeqs, p, q, tot);
            calculateParamsParallel_K2P(rowId, blockID, seqLen, compressedSeqs, p, q, tot);
            if (tx == 0) {
                if (tot == 0) {
                    dist[blockID] = 1.0;
                } else {
                    double pp=double(p)/tot,qq=double(q)/tot;
                    if(distanceType==DIST_KIMURA2P) {
                        double a1 = 1.0 - 2.0*pp - qq;
                        double a2 = 1.0 - 2.0*qq;
                        if (a1 <= 1e-6) a1 = 1e-6;
                        if (a2 <= 1e-6) a2 = 1e-6;
                        dist[blockID]=-0.5*log(a1*sqrt(a2));
                    } else {
                        double d1 = 1.0 - 2.0*pp - qq;
                        double d2 = 1.0 - 2.0*qq;
                        if (d1 <= 1e-6) d1 = 1e-6;
                        if (d2 <= 1e-6) d2 = 1e-6;
                        dist[blockID]=0.5*(1.0/d1+0.5/d2-1.5);
                    }
                }
            }
        }
        else if(distanceType==DIST_TAMURA){
            int p=0,q=0,tot=0,gc1=0,gc2=0;
            // calculateParams_TAMURA(rowId, idx, seqLen, compressedSeqs, p, q, tot, gc1, gc2);
            calculateParamsParallel_TAMURA(rowId, blockID, seqLen, compressedSeqs, p, q, tot, gc1, gc2);
            if (tx == 0) {
                if (tot == 0) {
                    dist[blockID] = 1.0;
                } else {
                    double pp=double(p)/tot,qq=double(q)/tot, c=double(gc1)/tot+double(gc2)/tot-2*double(gc1)*double(gc2)/tot/tot;
                    if (c <= 1e-9) c = 1e-9;
                    double a1 = 1.0 - pp/c - qq;
                    double a2 = 1.0 - 2.0*qq;
                    if (a1 <= 1e-6) a1 = 1e-6;
                    if (a2 <= 1e-6) a2 = 1e-6;
                    dist[blockID]=-c*log(a1)-0.5*(1-c)*log(a2);
                }
            }
        }
        else dist[blockID]=0.0;
    }
}

/** GTR (-d 7): rows firstRow .. firstRow+numRows-1 in one launch, batches of
 *  GTR_PAIR_BLOCK pairs per block (see gtrBatchBody); the model comes from
 *  c_gtrParams. Separate from MSADistConstruction so the existing distance
 *  kernel is unchanged. */
__global__ void __launch_bounds__(MashPlacement::GTR_PAIR_BLOCK) MSADistConstructionGTRRows(
    int firstRow, int numRows, const uint64_t * compressedSeqs, double * dist, int seqLen)
{
    MashPlacement::gtrRowsBody(firstRow, numRows, compressedSeqs, dist, seqLen, MashPlacement::c_gtrParams);
}

/** GTR row rowId (>= 1) into d_mashDist[0 .. rowId-1]. Callers ask for rows in
 *  increasing order (exact NJ, placement), each launch of one row being far
 *  too small to fill the GPU, so a cache miss computes rowId and the following
 *  rows, up to GTR_ROW_BATCH_PAIRS pairs, in one launch, and later rows are
 *  copied out of the cache. Distances depend only on the alignment and the
 *  model, so precomputing them is safe; a change of model empties the cache. */
static void gtrCachedRow(const MashPlacement::MSADeviceArrays& msa, const MashPlacement::GtrParams& gtr,
                         int rowId, double* d_mashDist)
{
    using namespace MashPlacement;
    gtrUploadParams(gtr);
    const bool sameModel = gtrSameModel(msa.gtrCacheModel, gtr);
    if (!sameModel || msa.gtrCacheFirst < 1 || rowId < msa.gtrCacheFirst || rowId >= msa.gtrCacheFirst + msa.gtrCacheRows) {
        int rows = 0;
        long long pairs = 0;
        while ((long long)rowId + rows < (long long)msa.numSequences &&
               (rows == 0 || pairs + rowId + rows <= GTR_ROW_BATCH_PAIRS)) {
            pairs += rowId + rows;
            ++rows;
        }
        if (pairs > msa.gtrRowCacheCapacity) {
            cudaFree(msa.d_gtrRowCache);
            msa.d_gtrRowCache = nullptr;
            msa.gtrRowCacheCapacity = 0;
            // Room for a full batch, but no more than the run can use.
            const long long n = (long long)msa.numSequences;
            const long long allPairs = n * (n - 1) / 2;
            const long long batch = allPairs < GTR_ROW_BATCH_PAIRS ? allPairs : GTR_ROW_BATCH_PAIRS;
            const long long capacity = pairs > batch ? pairs : batch;
            cudaError_t err = cudaMalloc(&msa.d_gtrRowCache, capacity * sizeof(double));
            if (err != cudaSuccess) {
                fprintf(stderr, "Gpu_ERROR: cudaMalloc failed (GTR row cache, %lld doubles): %s\n",
                        capacity, cudaGetErrorString(err));
                exit(1);
            }
            msa.gtrRowCacheCapacity = capacity;
        }
        MSADistConstructionGTRRows<<<gtrBatchGrid(pairs), GTR_PAIR_BLOCK>>>(
            rowId, rows, msa.d_compressedSeqs, msa.d_gtrRowCache, msa.seqLen);
        msa.gtrCacheFirst = rowId;
        msa.gtrCacheRows = rows;
        msa.gtrCacheModel = gtr;
    }
    const long long offset = gtrRowsOffset(rowId - msa.gtrCacheFirst, msa.gtrCacheFirst);
    cudaMemcpyAsync(d_mashDist, msa.d_gtrRowCache + offset, (size_t)rowId * sizeof(double),
                    cudaMemcpyDeviceToDevice, 0);
}

/** Launch MSADistConstruction for row rowId; threadNum 1024 used internally for distance logic. */
void MashPlacement::MSADeviceArrays::distConstructionOnGpu(Param& params, int rowId, double* d_mashDist) const {
    int threadNum = 1024, blockNum = 1024;
    requireGtrModel(params);
    if (params.distanceType == DIST_GTR) {
        if (rowId <= 0) return;
        gtrCachedRow(*this, params.gtr, rowId, d_mashDist);
        return;
    }
    MSADistConstruction <<<blockNum, threadNum>>> (
        rowId, 
        d_compressedSeqs, 
        d_mashDist, 
        seqLen,
        numSequences,
        params.distanceType,
        params.isProtein
    );
}



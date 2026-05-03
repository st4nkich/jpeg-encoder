#include "JPEG.h"
#include "NxNDCT.h"
#include <math.h>

#include "JPEGBitStreamWriter.h"


#define DEBUG(x) do{ qDebug() << #x << " = " << x;}while(0)



// quantization tables from JPEG Standard, Annex K
uint8_t QuantLuminance[8*8] =
    { 16, 11, 10, 16, 24, 40, 51, 61,
      12, 12, 14, 19, 26, 58, 60, 55,
      14, 13, 16, 24, 40, 57, 69, 56,
      14, 17, 22, 29, 51, 87, 80, 62,
      18, 22, 37, 56, 68,109,103, 77,
      24, 35, 55, 64, 81,104,113, 92,
      49, 64, 78, 87,103,121,120,101,
      72, 92, 95, 98,112,100,103, 99 };
uint8_t QuantChrominance[8*8] =
    { 17, 18, 24, 47, 99, 99, 99, 99,
      18, 21, 26, 66, 99, 99, 99, 99,
      24, 26, 56, 99, 99, 99, 99, 99,
      47, 66, 99, 99, 99, 99, 99, 99,
      99, 99, 99, 99, 99, 99, 99, 99,
      99, 99, 99, 99, 99, 99, 99, 99,
      99, 99, 99, 99, 99, 99, 99, 99,
      99, 99, 99, 99, 99, 99, 99, 99 };

static char quantizationMatrix[64] =
{
    16, 11, 10, 16, 24, 40, 51, 61,
    12, 12, 14, 19, 26, 58, 60, 55,
    14, 13, 16, 24, 40, 57, 69, 56,
    14, 17, 22, 29, 51, 87, 80, 62,
    18, 22, 37, 56, 68, 109, 103, 77,
    24, 35, 55, 64, 81, 104, 113, 92,
    49, 64, 78, 87, 103, 121, 120, 101,
    72, 92, 95, 98, 112, 100, 103, 99
};

// Zig-zag redosled indeksa za 8x8 blok
static const uint8_t ZigZagTable[64] =
{
     0,  1,  8, 16,  9,  2,  3, 10,
    17, 24, 32, 25, 18, 11,  4,  5,
    12, 19, 26, 33, 40, 48, 41, 34,
    27, 20, 13,  6,  7, 14, 21, 28,
    35, 42, 49, 56, 57, 50, 43, 36,
    29, 22, 15, 23, 30, 37, 44, 51,
    58, 59, 52, 45, 38, 31, 39, 46,
    53, 60, 61, 54, 47, 55, 62, 63
};

struct imageProperties{
    int width;
    int height;
    int16_t* coeffs;
};


void DCTUandV(const char input[], int16_t output[], int N, double* DCTKernel)
{
    double* temp = new double[N*N];
    double* DCTCoefficients = new double[N*N];

    double sum;
    for (int i = 0; i <= N - 1; i++)
    {
        for (int j = 0; j <= N - 1; j++)
        {
            sum = 0;
            for (int k = 0; k <= N - 1; k++)
            {
                sum = sum + DCTKernel[i*N+k] * (input[k*N+j]);
            }
            temp[i*N + j] = sum;
        }
    }

    for (int i = 0; i <= N - 1; i++)
    {
        for (int j = 0; j <= N - 1; j++)
        {
            sum = 0;
            for (int k = 0; k <= N - 1; k++)
            {
                sum = sum + temp[i*N+k] * DCTKernel[j*N+k];
            }
            DCTCoefficients[i*N+j] = sum;
        }
    }

    for(int i = 0; i < N*N; i++)
    {
        output[i] = floor(DCTCoefficients[i]+0.5);
    }

    delete[] temp;
    delete[] DCTCoefficients;

    return;
}

uint8_t quantQuality(uint8_t quant, uint8_t quality) {
    int16_t q = quality < 50 ? 5000 / quality : 200 - quality * 2;
    return clamp((quant * q + 50) / 100, 1, 255);
}

static void doZigZag(int16_t block[], uint8_t quantizationBlock[], int N, int DCTorQuantization)
{
    if(DCTorQuantization == 0)
    {
        int16_t temp[64];
        for(int i = 0; i < N*N; i++)
            temp[i] = block[ZigZagTable[i]];
        for(int i = 0; i < N*N; i++)
            block[i] = temp[i];
    }
    else
    {
        for(int i = 0; i < N*N; i++)
            block[i] = (int16_t)quantizationBlock[ZigZagTable[i]];
    }
}

imageProperties performDCT(char input[], int xSize, int ySize, int N, uint8_t quality, bool isChroma)
{
    imageProperties result;
    result.width  = xSize;
    result.height = ySize;

    int numBlocksX = xSize / N;
    int numBlocksY = ySize / N;
    int totalBlocks = numBlocksX * numBlocksY;

    result.coeffs = new int16_t[totalBlocks * N * N];

    double* DCTKernel = new double[N*N];
    GenerateDCTmatrix(DCTKernel, N);

    uint8_t* quantTable = isChroma ? QuantChrominance : QuantLuminance;
    uint8_t scaledQuant[64];
    for(int i = 0; i < 64; i++)
        scaledQuant[i] = quantQuality(quantTable[i], quality);

    char* block      = new char[N*N];
    int16_t* dctOut  = new int16_t[N*N];

    for(int by = 0; by < numBlocksY; by++)
    {
        for(int bx = 0; bx < numBlocksX; bx++)
        {
            for(int row = 0; row < N; row++)
                for(int col = 0; col < N; col++)
                    block[row*N + col] = input[(by*N + row)*xSize + (bx*N + col)];

            if(isChroma)
                DCTUandV(block, dctOut, N, DCTKernel);
            else
                DCT(block, dctOut, N, DCTKernel);

            for(int i = 0; i < N*N; i++)
                dctOut[i] = (int16_t)floor((double)dctOut[i] / scaledQuant[i] + 0.5);

            doZigZag(dctOut, nullptr, N, 0);

            int blockIndex = by * numBlocksX + bx;
            for(int i = 0; i < N*N; i++)
                result.coeffs[blockIndex * N*N + i] = dctOut[i];
        }
    }

    delete[] block;
    delete[] dctOut;
    delete[] DCTKernel;

    return result;
}

void performJPEGEncoding(uchar Y_buff[], char U_buff[], char V_buff[], int xSize, int ySize, int quality)
{
    DEBUG(quality);

    const int N = 8;

    // Konvertuj Y iz uchar u signed (oduzmi 128)
    char* Y_signed = new char[xSize * ySize];
    for(int i = 0; i < xSize * ySize; i++)
        Y_signed[i] = (char)((int)Y_buff[i] - 128);

    // Prosiri Y na visekratnik 16, U/V na visekratnik 8
    char* Y_ext = nullptr;
    char* U_ext = nullptr;
    char* V_ext = nullptr;
    int newXSizeY, newYSizeY;
    int newXSizeUV, newYSizeUV;

    extendBorders(Y_signed, xSize,   ySize,   16, &Y_ext, &newXSizeY,  &newYSizeY);
    extendBorders(U_buff,   xSize/2, ySize/2, N,  &U_ext, &newXSizeUV, &newYSizeUV);
    extendBorders(V_buff,   xSize/2, ySize/2, N,  &V_ext, &newXSizeUV, &newYSizeUV);

    // Pripremi scaled kvantizacione tabele
    uint8_t scaledLuma[64];
    uint8_t scaledChroma[64];
    for(int i = 0; i < 64; i++)
    {
        scaledLuma[i]   = quantQuality(QuantLuminance[i],   (uint8_t)quality);
        scaledChroma[i] = quantQuality(QuantChrominance[i], (uint8_t)quality);
    }

    // Zigzag kvantizacionih tabela za zapis u fajl
    int16_t lumaZZ[64];
    int16_t chromaZZ[64];
    doZigZag(lumaZZ,   scaledLuma,   N, 1);
    doZigZag(chromaZZ, scaledChroma, N, 1);

    uint8_t lumaQuantZZ[64];
    uint8_t chromaQuantZZ[64];
    for(int i = 0; i < 64; i++)
    {
        lumaQuantZZ[i]   = (uint8_t)lumaZZ[i];
        chromaQuantZZ[i] = (uint8_t)chromaZZ[i];
    }

    // Zapis zaglavlja
    auto s = new JPEGBitStreamWriter("example.jpg");
    s->writeHeader();
    s->writeQuantizationTables(lumaQuantZZ, chromaQuantZZ);
    s->writeImageInfo(xSize, ySize);
    s->writeHuffmanTables();

    // DCT kernel
    double* DCTKernel = new double[N*N];
    GenerateDCTmatrix(DCTKernel, N);

    char    blockY[64];
    char    blockUV[64];
    int16_t dctOut[64];
    int16_t zigzagOut[64];

    int mcuCols = newXSizeY  / 16;
    int mcuRows = newYSizeY  / 16;

    // Iteracija kroz MCU blokove: po sirini pa po visini
    for(int mcuRow = 0; mcuRow < mcuRows; mcuRow++)
    {
        for(int mcuCol = 0; mcuCol < mcuCols; mcuCol++)
        {
            // 4 Y bloka: gornji-levi, gornji-desni, donji-levi, donji-desni
            // col offset: 0,8,0,8  row offset: 0,0,8,8
            int yColOff[4] = {0, 8, 0, 8};
            int yRowOff[4] = {0, 0, 8, 8};

            for(int b = 0; b < 4; b++)
            {
                int startCol = mcuCol * 16 + yColOff[b];
                int startRow = mcuRow * 16 + yRowOff[b];

                for(int row = 0; row < N; row++)
                    for(int col = 0; col < N; col++)
                        blockY[row*N + col] = Y_ext[(startRow + row) * newXSizeY + (startCol + col)];

                DCTUandV(blockY, dctOut, N, DCTKernel);

                for(int i = 0; i < 64; i++)
                    dctOut[i] = (int16_t)floor((double)dctOut[i] / scaledLuma[i] + 0.5);

                for(int i = 0; i < 64; i++)
                    zigzagOut[i] = dctOut[i];
                doZigZag(zigzagOut, nullptr, N, 0);

                s->writeBlockY(zigzagOut);
            }

            // 1 U blok
            {
                int startCol = mcuCol * 8;
                int startRow = mcuRow * 8;

                for(int row = 0; row < N; row++)
                    for(int col = 0; col < N; col++)
                        blockUV[row*N + col] = U_ext[(startRow + row) * newXSizeUV + (startCol + col)];

                DCTUandV(blockUV, dctOut, N, DCTKernel);

                for(int i = 0; i < 64; i++)
                    dctOut[i] = (int16_t)floor((double)dctOut[i] / scaledChroma[i] + 0.5);

                for(int i = 0; i < 64; i++)
                    zigzagOut[i] = dctOut[i];
                doZigZag(zigzagOut, nullptr, N, 0);

                s->writeBlockU(zigzagOut);
            }

            // 1 V blok
            {
                int startCol = mcuCol * 8;
                int startRow = mcuRow * 8;

                for(int row = 0; row < N; row++)
                    for(int col = 0; col < N; col++)
                        blockUV[row*N + col] = V_ext[(startRow + row) * newXSizeUV + (startCol + col)];

                DCTUandV(blockUV, dctOut, N, DCTKernel);

                for(int i = 0; i < 64; i++)
                    dctOut[i] = (int16_t)floor((double)dctOut[i] / scaledChroma[i] + 0.5);

                for(int i = 0; i < 64; i++)
                    zigzagOut[i] = dctOut[i];
                doZigZag(zigzagOut, nullptr, N, 0);

                s->writeBlockV(zigzagOut);
            }
        }
    }

    s->finishStream();

    delete[] DCTKernel;
    delete[] Y_signed;
    delete[] Y_ext;
    delete[] U_ext;
    delete[] V_ext;
    delete s;
}

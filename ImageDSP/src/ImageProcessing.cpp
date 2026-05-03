#include "ImageProcessing.h"
#include "ColorSpaces.h"
#include "JPEG.h"

#include <cmath>

#include <QDebug>
#include <QString>
#include <QImage>

void imageProcessingFun(const QString& progName, QImage& outImgs, const QImage& inImgs, const QVector<double>& params)
{
    // Konvertuj ulaznu sliku u RGB888 (3 bajta po pikselu: R, G, B)
    QImage inputRGB = inImgs.convertToFormat(QImage::Format_RGB888);

    int X_SIZE = inputRGB.width();
    int Y_SIZE = inputRGB.height();

    /* Create buffers for YUV image */
    uchar* Y_buff = new uchar[X_SIZE * Y_SIZE];
    char*  U_buff = new char[(X_SIZE / 2) * (Y_SIZE / 2)];
    char*  V_buff = new char[(X_SIZE / 2) * (Y_SIZE / 2)];

    /* Convert input image to YUV420 image */
    RGBtoYUV420(inputRGB.bits(), X_SIZE, Y_SIZE, Y_buff, U_buff, V_buff);

    if(progName == QString("JPEG Encoder"))
    {
        /* Perform JPEG Encoding */
        performJPEGEncoding(Y_buff, U_buff, V_buff, X_SIZE, Y_SIZE, (int)params[0]);
    }

    /* Load encoded JPEG as output */
    outImgs = QImage("example.jpg");

    /* Delete used memory buffers */
    delete[] Y_buff;
    delete[] U_buff;
    delete[] V_buff;
}

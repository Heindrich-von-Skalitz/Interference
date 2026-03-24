#include"MyMath.h"
#include<chrono>
#include<random>
#include<fstream>
#include<iomanip>
#include<string>
#include<algorithm>
#include<string>

int random(int min, int max) {
    if (min > max) {
        throw std::invalid_argument("Invalid range: min > max");
    }
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_int_distribution<int> dist;
    dist.param(std::uniform_int_distribution<int>::param_type(min, max));
    return dist(gen);
}

//std::string get_current_time_string() {
//    std::time_t now = std::time(nullptr);
//    std::tm* tm_ptr;
//    localtime_s(tm_ptr, &now);
//    char buffer[80];
//    std::strftime(buffer, sizeof(buffer), "%Y-%m-%d %H:%M:%S", tm_ptr);
//    return std::string(buffer);
//}
std::string get_current_time_string() {
    std::time_t now = std::time(nullptr);
    std::tm tm_struct{};       // 栈上分配 tm 结构体
    std::tm* tm_ptr = &tm_struct; // 初始化指针指向有效内存

    // 注意: localtime_s 的第一个参数是目标 tm 指针，第二个是源 time_t 指针
    localtime_s(tm_ptr, &now); // 修正参数顺序（若为 Windows 环境）

    char buffer[80];
    std::strftime(buffer, sizeof(buffer), "%Y-%m-%d_%H-%M-%S", tm_ptr);
    return std::string(buffer);
}

void writeData(std::vector<double> inp1, std::vector<double> inp2, std::string comment);
void writeData(std::vector<double> inp1, std::vector<double> inp2, std::vector<double> inp3, std::string comment);
void writeData(std::vector<double> inp1, std::vector<double> inp2, std::vector<double> inp3, std::vector<double> inp4, std::string comment);
void young1(double L_, double lambda_, double I1_, double I2_, double d_, double X_, double N_);//mm
void young2(double L_, double lambda1_, double lambda2_, double I1_, double I2_, double d_, double X_, double N_);
void young3(double L_, double lambda1_, double lambda2_, double I1_, double I2_, double d_, double X_, int N_, int n_);
std::vector<double> computeContrast(std::vector<double> inp_, int N_);
complex computeMinMax(std::vector<double> inp_);
void fresnel(double L_, double lambda_, double I_, double b, double X_, int N);//N=2^n
void Fraunhofer1(double L_, double lambda_, double I_, double b, double d, double X_, int N);//N=2^n
void FabriPerot1(double f, double lambda, double I, double H, double R, double phi0, int N);//phi0<1.57
void FabriPerot_Mercury(double f, double I, double H, double R, double phi0, int N);//phi0<1.57

//6函数
//6函数
//6函数
//6函数
//6函数
//姜平等式：主=dz/dt=6
int main()
{
    system("mkdir Data");
    system("mkdir Images");
    system("cls");
    FabriPerot_Mercury(139, 1, 3, 0.59, 0.05, 4096);
}

void writeData(std::vector<double> inp1, std::vector<double> inp2, std::string comment) {
    std::string fileName = "./Data/" + get_current_time_string() + ".txt";
    std::ofstream out("./Data/latest.txt"), history(fileName);
    if (!out.is_open() || !history.is_open()) {
        std::cerr << "Failed to open file!" << std::endl;
        return;
    }
    if (inp1.size() != inp2.size()) {
        std::cerr << "SIZE ERROR!" << std::endl;
        return;
    }
    out << "#" << comment << std::endl;
    history << "#" << comment << std::endl;
    for (int i = 0; i < inp1.size(); i++) {
        out << inp1[i] << " " << inp2[i] << std::endl;
        history << inp1[i] << " " << inp2[i] << std::endl;
    }
    out.close();
    history.close();
    std::cout << "Data successfully saved in ./Data/latest.txt and " << fileName << " !" << std::endl;
    system("python plot.py");
}
void writeData(std::vector<double> inp1, std::vector<double> inp2, std::vector<double> inp3, std::string comment) {
    std::string fileName = "./Data/" + get_current_time_string() + ".txt";
    std::ofstream out("./Data/latest.txt"), history(fileName);
    if (!out.is_open() || !history.is_open()) {
        std::cerr << "Failed to open file!" << std::endl;
        return;
    }
    if (inp1.size() != inp2.size()) {
        std::cerr << "SIZE ERROR!" << std::endl;
        return;
    }
    out << "#" << comment << std::endl;
    history << "#" << comment << std::endl;
    for (int i = 0; i < inp1.size(); i++) {
        out << inp1[i] << " " << inp2[i] << " " << inp3[i] << std::endl;
        history << inp1[i] << " " << inp2[i] << " " << inp3[i] << std::endl;
    }
    out.close();
    history.close();
    std::cout << "Data successfully saved in ./Data/latest.txt and " << fileName << " !" << std::endl;
    system("python plot1.py");
}

void young1(double L_, double lambda_, double I1_, double I2_, double d_, double X_, double N_) {//mm
    std::vector<double> coors(N_);
    std::vector<double> intens(N_);
    double tmp;
    for (int i = 0; i < N_; i++) {
        coors[i] = -X_ / 2 + X_ / (N_ - 1) * i;
        tmp = (((exp((complex(0, 1) * 2 * pi / lambda_) * (sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)))) / sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)) * I1_) + (exp((complex(0, 1) * 2 * pi / lambda_) * (sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)))) / sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)) * I2_)).abs());
        intens[i] = tmp * tmp;
    }
    writeData(coors, intens, "Интерференция Схемы Юнга двух монохроматических точечных источников");
}

void young2(double L_, double lambda1_, double lambda2_, double I1_, double I2_, double d_, double X_, double N_) {
    std::vector<double> coors(N_);
    std::vector<double> intens(N_);
    std::vector<double> contrast(N_);
    double tmp;
    for (int i = 0; i < N_; i++) {
        coors[i] = -X_ / 2 + X_ / (N_ - 1) * i;
        tmp = ((exp((complex(0, 1) * 2 * pi / lambda1_) * (sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)))) / sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)) * I1_) + (exp((complex(0, 1) * 2 * pi / lambda1_) * (sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)))) / sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)) * I2_) + ((exp((complex(0, 1) * 2 * pi / lambda2_) * (sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)))) / sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)) * I1_) + (exp((complex(0, 1) * 2 * pi / lambda2_) * (sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)))) / sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)) * I2_))).abs();
        intens[i] = tmp * tmp;
    }
    contrast = computeContrast(intens, N_ / 25);
    writeData(coors, intens, contrast, "Интерференция Схемы Юнга двух квазимонохроматических точечных источников");
}

void young3(double L_, double lambda1_, double lambda2_, double I1_, double I2_, double d_, double X_, int N_, int n_) {
    std::vector<double> coors(N_);
    std::vector<double> intens(N_);
    std::vector<double> contrast(N_);
    double tmp = 0;
    double dl = lambda2_ - lambda1_;
    dl /= n_ - 1;
    for (int i = 0; i < N_; i++) {
        coors[i] = -X_ / 2 + X_ / (N_ - 1) * i;
        tmp = 0;
        for (int j = 0; j < n_; j++) {
            tmp += (((exp((complex(0, 1) * 2 * pi / (lambda1_ + dl * j)) * (sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)))) / sqrt(L_ * L_ + (coors[i] - d_ / 2) * (coors[i] - d_ / 2)) * I1_) + (exp((complex(0, 1) * 2 * pi / (lambda1_ + dl * j)) * (sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)))) / sqrt(L_ * L_ + (coors[i] + d_ / 2) * (coors[i] + d_ / 2)) * I2_)).abs());
        }
        tmp /= n_;
        intens[i] = tmp * tmp;
    }
    contrast = computeContrast(intens, N_/25);
    writeData(coors, intens, contrast, "Интерференция Схемы Юнга спектра с шириной");
}

std::vector<double> computeContrast(std::vector<double> inp_,int N_) {
    int size = inp_.size();
    std::vector<double>contrastres(size), tmp(N_);
    complex minmax;
    for (int i = N_ / 2; i < size - N_ / 2; i++) {
        for (int j = 0; j < N_; j++) {
            tmp[j] = inp_[i + j - N_ / 2];
        }
        minmax = computeMinMax(tmp);
        contrastres[i] = (minmax.re - minmax.im) / (minmax.re + minmax.im);
    }
    return contrastres;
}

complex computeMinMax(std::vector<double> inp_) {
    complex out = complex(inp_[0], inp_[0]);
    for (int i = 1; i < inp_.size(); i++) {
        if (inp_[i] > out.re) {
            out.re = inp_[i];
        }
        if (inp_[i] < out.im) {
            out.im = inp_[i];
        }
    }
    return out;
}

void fresnel(double L_, double lambda_, double I_, double b, double X_, int N) {//mm
    std::vector<complex> inputLightField(N), outputLightField(N), kernel(N);
    std::vector<double> coordinate(N), out(N), in(N);
    double dx = X_ / (N - 1);
    //std::cout << b;
    for (int i = 0; i < N; i++) {
        coordinate[i] = -X_ / 2 + i * dx;
    }
    for (int i = 0; i < N; i++) {
        kernel[i] = exp(complex(0, 1) * pi * (coordinate[i] * coordinate[i]) / (L_ * lambda_));
        if (abs(coordinate[i]) < b / 2){
            inputLightField[i] = I_;
        }
        else {
            inputLightField[i] = 0;
        }
    }
    //std::cout<<inputLightField.size()<<" "<< outputLightField.size() << " ";
    complex A = complex(0, -1) * exp(complex(0, 1) * L_ * pi / lambda_) / (2E6 * L_ * lambda_);
    outputLightField = fftshift(ifft(fft(inputLightField) * fft(kernel)));
    for (int i = 0; i < N; i++) {
        outputLightField[i] = outputLightField[i] * A;
        out[i] = outputLightField[i].abs() * outputLightField[i].abs();
        in[i] = inputLightField[i].abs() * inputLightField[i].abs();
    }
    writeData(coordinate, out, in, "Fresnel");
}


void Fraunhofer1(double L_, double lambda_, double I_, double b, double d, double X_, int N) {
    std::vector<complex> inputLightField(N), outputLightField(N), kernel(N);
    std::vector<double> coordinate(N), out(N), in(N), contrast;
    double dx = X_ / (N - 1);
    //std::cout << b;
    for (int i = 0; i < N; i++) {
        coordinate[i] = -X_ / 2 + i * dx;
    }
    for (int i = 0; i < N; i++) {
        kernel[i] = exp(complex(0, 1) * pi * (coordinate[i] * coordinate[i]) / (L_ * lambda_));
        if ((abs(coordinate[i]-d/2) < b / 2) || (abs(coordinate[i] + d / 2) < b / 2)) {
            inputLightField[i] = I_;
        }
        else {
            inputLightField[i] = 0;
        }
    }
    //std::cout<<inputLightField.size()<<" "<< outputLightField.size() << " ";
    complex A = complex(0, -1) * exp(complex(0, 1) * L_ * pi / lambda_) / (2E6 * L_ * lambda_);
    outputLightField = fftshift(ifft(fft(inputLightField) * fft(kernel)));
    for (int i = 0; i < N; i++) {
        outputLightField[i] = outputLightField[i] * A;
        out[i] = outputLightField[i].abs() * outputLightField[i].abs();
    }
    contrast = computeContrast(out, N/10);
    writeData(coordinate, out, contrast, "Fraunhofer");
}

void FabriPerot1(double f, double lambda, double I, double H, double R,double phi0, int N) {
    double F = 4 * R / ((1 - R) * (1 - R)), dphi = 2*phi0 / (N - 1), phi, delta;
    std::vector<double> coor(N), intens(N);
    for (int i = 0; i < N; i++) {
        phi = -phi0 + dphi * i;
        delta = 2*pi * H * cos(phi) / lambda;
        coor[i] = f * tan(phi);
        intens[i] = I / (1 + F * sin(delta) * sin(delta));
    }
    writeData(coor, intens, "Fabri-Perot");
}


void writeData(std::vector<double> inp1, std::vector<double> inp2, std::vector<double> inp3, std::vector<double> inp4, std::string comment) {
    std::string fileName = "./Data/" + get_current_time_string() + ".txt";
    std::ofstream out("./Data/latest.txt"), history(fileName);
    if (!out.is_open() || !history.is_open()) {
        std::cerr << "Failed to open file!" << std::endl;
        return;
    }
    if (inp1.size() != inp2.size()) {
        std::cerr << "SIZE ERROR!" << std::endl;
        return;
    }
    out << "#" << comment << std::endl;
    history << "#" << comment << std::endl;
    for (int i = 0; i < inp1.size(); i++) {
        out << inp1[i] << " " << inp2[i] << " " << inp3[i] << " " << inp4[i] << std::endl;
        history << inp1[i] << " " << inp2[i] << " " << inp3[i] << " " << inp4[i] << std::endl;
    }
    out.close();
    history.close();
    std::cout << "Data successfully saved in ./Data/latest.txt and " << fileName << " !" << std::endl;
    system("python plot2.py");
}

void FabriPerot_Mercury(double f, double I, double H, double R, double phi0, int N) {
    double F = 4 * R / ((1 - R) * (1 - R)), dphi = phi0 / (N - 1), phi, deltay, deltag, deltab;
    std::vector<double> coor(N), intensy(N), intensg(N), intensb(N);
    for (int i = 0; i < N; i++) {
        phi = 0 + dphi * i;
        deltay = 2 * pi * H * cos(phi) / 578E-6;
        deltag = 2 * pi * H * cos(phi) / 546.073E-6;
        deltab = 2 * pi * H * cos(phi) / 435.834E-6;
        coor[i] = f * tan(phi);
        intensy[i] = I / (1 + F * sin(deltay) * sin(deltay));
        intensg[i] = I / (1 + F * sin(deltag) * sin(deltag));
        intensb[i] = I / (1 + F * sin(deltab) * sin(deltab));
    }
    for (int i = 1; i < N-1; i++) {
        if (intensg[i - 1]<intensg[i] && intensg[i]>intensg[i + 1]) {
            std::cout << coor[i] << std::endl;
        }
    }
    writeData(coor, intensy, intensg, intensb, "Fabri-Perot");
}
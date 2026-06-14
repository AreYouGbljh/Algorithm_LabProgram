#include <iostream>
#include <random>
#include <cmath>
#include <vector>

using namespace std;

double F(double x);
double G(double x);

void Sympson(double a = 0, double b = 1.6, int n = 100000);
double MonteKarlo(double a = 0, double b = 1.6, int n = 100000);
void dispersionMK();
void DichM();
void NewtonM();
void Iteration(float A[3][3], float B[3]);
void JordanGauss(float A[3][3], float B[3]);
void OutForJG(float A[3][3], float B[3]);
void Rafson();

vector <vector<float>> Yacob(float x1, float x2){
    vector<vector<float>> W(2,vector<float>(2));
    W[0][0] = cos(x1);
    W[0][1] = 2;
    W[1][0] = 1;
    W[1][1] = -sin(x2-1);
    return W;
} 

vector <float> Form(vector <float> X){
    vector <float> f;
    f.push_back(sin(X[0]) + 2 * X[1] - 2);
    f.push_back(cos(X[1] - 1) + X[0] - 0.7);
    return f;
}

int main(){
    // cout << "Sympson Method: ";
    // Sympson(); // точность ответа необходимо добавить
    //cout << "Monte-Karlo Method: ";
    //dispersionMK();
    // cout << "Iteration method: " << endl;
    float A[3][3] = {
        {2, 0, 1},
        {1,-3, 1},
        {1, 1, 3}
    };
    float B[3] = {1, 2, 4};
    Iteration(A, B);
    JordanGauss(A,B);
    // cout << "The Dichotomy method: ";
    // DichM();
    // cout << "The Newton method: ";
    NewtonM();
    cout << "The Rafson method: " << endl; 
    Rafson();
}

double F(double x){
    return sqrt(sin(x)) * cos(0.5 * x);
}

double G(double x){
    return log(x)/log(10) - 1/pow(x,2);
}

double Gp(double x){
    return ((pow(x,2)/log(10))+2)/pow(x,3);
}

void Sympson(double a, double b, int n){
// F(x) = sqrt(sin(x)) * cos(0.5*x). Вычислить интеграл
    double S = 0, c = 0, k = 0;
    double h = (b - a) /(n);
    S = F(a)+ F(b);
    for (int i = 1; i < n-1; i++){
        if (i % 2 == 1){
            c += F(a+i*h);
        }
        else{
            k += F(a+i*h);
        }
    }
    S += 4*c + 2*k;
    S *= h/3;
    cout << S << endl;
}

double MaxF(double a, double b){
    double max = a;
    for(a += 0.0001; a <=b; a+=0.0001){
        if(F(a) > max) max = F(a);
    }
    return max;
}

double MonteKarlo(double a, double b, int n){
    int count = 0;
    double S = 0;
    double x, y, max = MaxF(a,b);
    for (int i = 0; i < n; i++){
        x = (double)rand()/(double) RAND_MAX*(b - a)+a;
        y = (double)rand()/(double) RAND_MAX*(max - 0)+0;
        if (F(x) >= y) count++;
    }
    S = count*b*max/n;
    return S;
}

void dispersionMK(){
    double s = 0, s0;
    int count = 0;
    do{
        s0 = s;
        s+=MonteKarlo(); // расчет точности полученного ответа в колличестве (стандартное отклонение средних)
        //cout << S/(i+1) << " ";
        count++;
    }while (fabs((s - s0)/s) > 0.01);
    s /= count;
    cout << s << endl << count << endl;
}

void Iteration(float A[3][3], float B[3]){
    int count = 0;
    float X0[3], X[3];
    double D[3];

    X0[0] = B[0]/A[0][0]; 
    X0[1] = B[1]/A[1][1];
    X0[2] = B[2]/A[2][2];

    do{
        count ++;
        X[0] = (B[0] - A[0][1] * X0[1] - A[0][2] * X0[2])/A[0][0]; //x1 = (b1 - a12x2 - a13x3) / a11
        X[1] = (B[1] - A[1][0] * X0[0] - A[1][2] * X0[2])/A[1][1]; //x2 = (b2 - a21x1 - a23x3) / a22
        X[2] = (B[2] - A[2][0] * X0[0] - A[2][1] * X0[1])/A[2][2]; //x3 = (b3 - a31x1 - a32x2) / a33

        D[0] = fabs((X[0] - X0[0])/X[0]);
        D[1] = fabs((X[1] - X0[1])/X[1]);
        D[2] = fabs((X[2] - X0[2])/X[2]);

        //cout << "X01 = " << X0[0] << " X02 = " << X0[1] << " X03 = " << X0[2] << endl;
        //cout << "D1 = " << D[0] << " D2 = " << D[1] << " D3 = " << D[2] << endl << endl;

        X0[0] = X[0];
        X0[1] = X[1];
        X0[2] = X[2];  
    }while (D[0] > 0.01 || D[1] > 0.01 || D[2] > 0.01);

    cout << "X1 = " << X[0] << " X2 = " << X[1] << " X3 = " << X[2] << endl;
}

vector <float> Points(float begin = 0.5, float end = 3){
    vector <float> P;
    for(float i = begin; i < end; i+=0.5){
        if((G(i) < 0 && G(i+0.5) > 0)||(G(i) > 0 && G(i+0.5) < 0)){
            P.push_back(i); P.push_back(i+0.5);
            break;
        }
    }
    return P;
}

void DichM(){
    //ln(x)/ln(10)-1/x^2 = 0
    vector <float> ps = Points();
    short count = 0;
    float a, b, x;
    a = ps[0]; b = ps[1];
    do{
        x = (a+b)/2;
        if((G(a) < 0 && G(x) > 0)||(G(a) > 0 && G(x) < 0)) b = x;
        if((G(b) < 0 && G(x) > 0)||(G(b) > 0 && G(x) < 0)) a = x;
        //cout << fabs(b-a) << endl;
        count++;
    }while(fabs(b-a) > 0.0001);
    cout << x << " count of iteration: " << count << endl;
}

void NewtonM(){
    // F'(x) = ((x^2/ln(10)+2)/x^3
    vector <float> ps = Points();
    int count = 0;
    float a, b, x = a;
    a = ps[0]; b = ps[1]; 
    do{
        a = x;
        x = a - (G(a)/Gp(a));
        count++;
    } while(fabs(x-a)/x > 0.01);
    cout << x << " count of iteration: " << count << endl;
}

void JordanGauss(float A[3][3], float B[3]){
    float crutch = A[0][0];
    A[0][0] /= crutch;
    A[0][1] /= crutch;
    A[0][2] /= crutch;
    B[0] /= crutch;

    A[1][1] = A[0][0]*A[1][1]-A[0][1]*A[1][0];
    A[2][1] = A[0][0]*A[2][1]-A[0][1]*A[2][0];
    A[1][2] = A[0][0]*A[1][2]-A[0][2]*A[1][0];
    A[2][2] = A[0][0]*A[2][2]-A[0][2]*A[2][0];
    B[1]= A[0][0]*B[1]-B[0]*A[1][0];
    B[2]= A[0][0]*B[2]-B[0]*A[2][0];

    A[1][0] = 0;
    A[2][0] = 0;
// -------------------------------------------
    crutch = A[1][1];
    A[1][1] /= crutch;
    A[1][2] /= crutch;
    B[1] /= crutch;

    A[0][2] = A[1][1]*A[0][2]-A[1][2]*A[0][1];
    A[2][2] = A[1][1]*A[2][2]-A[1][2]*A[2][1];
    B[0]= A[1][1]*B[0]-B[1]*A[0][1];
    B[2]= A[1][1]*B[2]-B[1]*A[2][1];

    A[0][1] = 0;
    A[2][1] = 0;
// -------------------------------------------
    crutch = A[2][2];
    A[2][2] /= crutch;
    B[2] /= crutch;

    B[0]= A[2][2]*B[0]-B[2]*A[0][2];
    B[1]= A[2][2]*B[1]-B[2]*A[1][2];

    A[0][2] = 0;
    A[1][2] = 0;

    //OutForJG(A, B);
    cout << "X1 = " << B[0] << " X2 = " << B[1] << " X3 = " << B[2] << endl;
}

void OutForJG(float A[3][3], float B[3]){
    cout << endl;
    for(int i = 0; i < 3; i++){
        cout << A[i][0] << "\t" << A[i][1] << "\t" << A[i][2] << "\t" << B[i] << endl;
    }
}

void Rafson(){
    // f1(x) = sin(x+1)-y = 1.2
    // f2(x) = 2x+cos(y) = 2
    vector <float> X, Xlast;
    float dX[2];
    X.push_back(0);
    X.push_back(1);;
    do{
        vector<vector<float>> W = Yacob(X[0], X[1]);
        vector <float> F = Form(X);
        Xlast = X;

        dX[1] = (F[1] * W[0][0] + F[0] * W[1][0])/(W[0][0]*W[1][1] + W[0][1] * W[1][0]);
        dX[0] = -1 * (W[1][1] * dX[1] + F[1])/W[1][0];
        X[0] +=dX[0]; X[1] += dX[1];

        cout << X[0] << " " << X[1] << endl;
        //cout << Xlast[0] << " " << Xlast[1] << endl;
    }while(fabs((X[0]-Xlast[0])/X[0]) > 0.01 || fabs((X[1]-Xlast[1])/X[1]) > 0.01 );
    cout << "x = " << X[0] << " y = " << X[1] << endl;    
}


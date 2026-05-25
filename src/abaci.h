#pragma once

typedef float Scalar;

Scalar DegToRad(Scalar deg);  // Convert from degrees to radians
Scalar RadToDeg(Scalar rad);  // Convert from radians to degrees.
Scalar Clamp(Scalar value, Scalar min, Scalar max);  // Clamps value between min & max.
Scalar LimitPi(Scalar theta);  // Limits angle between -PI & PI using modulus arithmetic
Scalar Mod2Pi(Scalar theta);  // Limits angle between zero & 2 PI using modulus arithmetic
bool FuzzyEqual(Scalar lhs, Scalar rhs, Scalar epsilon);  // Fuzzy comparison between two Scalar values.
Scalar Lerp(Scalar a, Scalar b, Scalar t);  // linear interpolation between a and b.
Scalar RandomScalar(Scalar min, Scalar max);  // returns a random scalar between min and max, closed interval

int RandomInt(int min, int max);  // returns a random integer between min and max, closed interval

//////////////////////////////////////////////////////

typedef struct Vector2 {
  Scalar x;
  Scalar y;
} Vector2;

typedef struct Complex {
  Scalar r;
  Scalar i;
} Complex;

Vector2 Vector2FromComplex(Complex c);
Vector2 Vector2Unit(Vector2 v);  // returns normalized v
Scalar Vector2Len(Vector2 v);  // returns length of v
Vector2 Vector2MinLen(Vector2 v, Scalar len);  // Returns a vector with the same direction, but with a Len() <= len.
Vector2 Vector2RandomUnit();  // Generates a random vector on the unit circle.
Scalar Vector2Dot(Vector2 a, Vector2 b);  // Dot product of two vectors.
Vector2 Vector2Lerp(Vector2 a, const Vector2 b, Scalar t);  // Linear interpolation between two vectors
Vector2 Vector2Neg(Vector2 v);  // return -v.
Vector2 Vector2Sub(Vector2 a, Vector2 b);  // Vector subtraction.
Vector2 Vector2Add(Vector2 a, Vector2 b);  // Vector addition
Vector2 Vector2Scale(Vector2 v, Scalar s);  // Multplies all elements of a vector by a scalar.
Vector2 Vector2Mul(Vector2 a, Vector2 b);  // Vector component-wise multiplication
Vector2 Vector2Div(Vector2 a, Vector2 b);  // Vector component-wise division
bool Vector2FuzzyEqual(Vector2 a, Vector2 b, Scalar epsilon);

Complex ComplexFromVector2(Vector2 v);
Complex ComplexUnit(Complex c);
Scalar ComplexLen(Complex c);
Complex ComplexMinLen(Complex c, Scalar len);  // Returns a vector with the same direction, but with a Len() <= len.
Complex ComplexRandomUnit();  // Generates a random complex number of unit length
Scalar ComplexDot(Complex a, Complex b);
Complex ComplexLerp(Complex a, Complex b, Scalar t);  // Linear interpolation between two vectors
Complex ComplexNeg(Complex c);
Complex ComplexAdd(Complex a, Complex b);
Complex ComplexSub(Complex a, Complex b);
Complex ComplexScale(Complex c, Scalar s);
Complex ComplexMul(Complex a, Complex b);
Complex ComplexDiv(Complex a, Complex b);
Complex ComplexConj(Complex c);
Complex ComplexSqrt(Complex c);  // Square root
Complex ComplexExp(Complex c);  // Exponent e ^ z
Complex ComplexExpI(Scalar s);  // e ^ (0 + xi)
Complex ComplexLog(Complex c);  // Natural Logarithm, ln(z)
bool ComplexFuzzyEqual(Complex a, Complex b, Scalar epsilon);


#if 0
//////////////////////////////////////////////////////

template <typename Scalar>
struct Vector3
{
    // Generates a random vector on the unit sphere.
    static Vector3 RandomUnitVector();

    // Uninitialized by default.
    Vector3() {}

    // Construct from three Scalars
    Vector3(Scalar xIn, Scalar yIn, Scalar zIn);

    // Set from three Scalars
    void Set(Scalar xIn, Scalar yIn, Scalar zIn);

    // Set all elements to zero
    void SetZero();

    // const array accessor
    Scalar operator[](int i) const;

    // array accessor
    Scalar& operator[](int i);

    // Returns a vector with same direction but unit length.
    Vector3 Unit() const;

    // Returns vector length.
    Scalar Len() const;

    // Returns length squared.
    Scalar LenSq() const;

    // Returns a vector with the same direction, but with a Len() <= len.
    Vector3 MinLen(Scalar len) const;

    // Returns basis vectors i, j & k.  Such that i is parallel to this.
    // j & k are orthonal to i and each other.
    void Basis(Vector3<Scalar>& iOut, Vector3<Scalar>& jOut, Vector3<Scalar>& kOut);

    Scalar x;
    Scalar y;
    Scalar z;
};

typedef Vector3<float> Vector3f;
typedef Vector3<double> Vector3d;

// Dot product of two vectors.
template <typename Scalar>
Scalar Dot(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Cross product of two vectors.
template <typename Scalar>
Vector3<Scalar> Cross(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Linear interpolation between two vectors
template <typename Scalar>
Vector3<Scalar> Lerp(const Vector3<Scalar>& a, const Vector3<Scalar>& b, Scalar t);

// Unary minus.
template <typename Scalar>
Vector3<Scalar> operator-(const Vector3<Scalar>& a);

// Vector subtraction.
template <typename Scalar>
Vector3<Scalar> operator-(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Vector addition.
template <typename Scalar>
Vector3<Scalar> operator+(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Vector addition.
template <typename Scalar>
Vector3<Scalar> operator+(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Vector decrement.
template <typename Scalar>
Vector3<Scalar>& operator-=(Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Multplies all elements of a vector by a scalar.
template <typename Scalar>
Vector3<Scalar> operator*(const Vector3<Scalar>& v, Scalar factor);

// Multplies all elements of a vector by a scalar.
template <typename Scalar>
Vector3<Scalar> operator*(Scalar factor, const Vector3<Scalar>& v);

// Vector multiplication
template <typename Scalar>
Vector3<Scalar> operator*(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Divides all elements of a vector by a scalar.
template <typename Scalar>
Vector3<Scalar> operator/(const Vector3<Scalar>& v, Scalar denominator);

// Multiplies a scalar to the reciprical of all elements in a vector.
template <typename Scalar>
Vector3<Scalar> operator/(Scalar numerator, const Vector3<Scalar>& v);

// Vector division.
template <typename Scalar>
Vector3<Scalar> operator/(const Vector3<Scalar>& a, const Vector3<Scalar>& b);

// Fuzzy comparison between two Vector3 values.
template <typename Scalar>
bool FuzzyEqual(const Vector3<Scalar>& rhs, const Vector3<Scalar>& lhs, Scalar epsilon = 0.0001);

//////////////////////////////////////////////////////

template <typename Scalar>
struct Vector4
{
    // Uninitialized by default.
    Vector4() {}

    // Construct from four Scalars.
    Vector4(Scalar xIn, Scalar yIn, Scalar zIn, Scalar wIn);

    // Set from four Scalars.
    void Set(Scalar xIn, Scalar yIn, Scalar zIn, Scalar wIn);

    // Set all elements to zero.
    void SetZero();

    // Returns a vector with same direction but unit length.
    Vector4 Unit() const;

    // Returns vector length.
    Scalar Len() const;

    // Returns length squared.
    Scalar LenSq() const;

    // Returns a vector with the same direction, but with a Len() <= len.
    Vector4 MinLen(Scalar len) const;

    // const array accessor
    Scalar operator[](int i) const;

    // array accessor
    Scalar& operator[](int i);

    Scalar x;
    Scalar y;
    Scalar z;
    Scalar w;
};

typedef Vector4<float> Vector4f;
typedef Vector4<double> Vector4d;

// Dot product of two vectors.
template <typename Scalar>
Scalar Dot(const Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Linear interpolation between two vectors
template <typename Scalar>
Vector4<Scalar> Lerp(const Vector4<Scalar>& a, const Vector4<Scalar>& b, Scalar t);

// Unary minus.
template <typename Scalar>
Vector4<Scalar> operator-(const Vector4<Scalar>& v);

// Vector subtraction.
template <typename Scalar>
Vector4<Scalar> operator-(const Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Vector addition.
template <typename Scalar>
Vector4<Scalar> operator+(const Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Vector addition.
template <typename Scalar>
Vector4<Scalar> operator+(const Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Vector decrement.
template <typename Scalar>
Vector4<Scalar>& operator-=(Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Multplies all elements of a vector by a scalar.
template <typename Scalar>
Vector4<Scalar> operator*(const Vector4<Scalar>& v, Scalar factor);

// Multplies all elements of a vector by a scalar.
template <typename Scalar>
Vector4<Scalar> operator*(Scalar factor, const Vector4<Scalar>& v);

// Vector multiplication.
template <typename Scalar>
Vector4<Scalar> operator*(const Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Divides all elements of a vector by a scalar.
template <typename Scalar>
Vector4<Scalar> operator/(const Vector4<Scalar>& v, Scalar denominator);

// Multiplies a scalar to the reciprical of all elements in a vector.
template <typename Scalar>
Vector4<Scalar> operator/(Scalar numerator, const Vector4<Scalar>& v);

// Vector division.
template <typename Scalar>
Vector4<Scalar> operator/(const Vector4<Scalar>& a, const Vector4<Scalar>& b);

// Fuzzy comparison between two Vector4 values.
template <typename Scalar>
bool FuzzyEqual(const Vector4<Scalar>& rhs, const Vector4<Scalar>& lhs, Scalar epsilon = 0.0001f);

//////////////////////////////////////////////////////

template <typename Scalar>
struct Quat
{
    // Create from axis and angle
    static Quat AxisAngle(const Vector3<Scalar>& axis, Scalar angle);

    // Create identity Quat
    static Quat Identity();

    // Uninitialized by default.
    Quat() {}

    // Construct from four Scalars.
    Quat(Scalar iIn, Scalar jIn, Scalar kIn, Scalar rIn);

    // const array accessor
    Scalar operator[](int i) const;

    // array accessor
    Scalar& operator[](int i);

    // Set from four Scalars.
    void Set(Scalar iIn, Scalar jIn, Scalar kIn, Scalar rIn);

    // Set all elements to zero.
    void SetZero();

    // Returns this quaternion normalized.
    Quat Unit() const;

    // Returns quat length.
    Scalar Len() const;

    // Returns quat length squared.
    Scalar LenSq() const;

    // Rotate a vector.
    Vector3<Scalar> Rotate(const Vector3<Scalar>& v) const;

    Scalar i;
    Scalar j;
    Scalar k;
    Scalar r;  // real part
};

typedef Quat<float> Quatf;
typedef Quat<double> Quatd;

// Dot product
template <typename Scalar>
Scalar Dot(const Quat<Scalar>& a, const Quat<Scalar>& b);

// Linear interpolation between two vectors
template <typename Scalar>
Quat<Scalar> Lerp(const Quat<Scalar>& a, const Quat<Scalar>& b, Scalar t);

// Quaternion conjugate
template <typename Scalar>
Quat<Scalar> operator~(const Quat<Scalar>& v);

// Unary minus.
template <typename Scalar>
Quat<Scalar> operator-(const Quat<Scalar>& v);

// Quaternion subtraction.
template <typename Scalar>
Quat<Scalar> operator-(const Quat<Scalar>& a, const Quat<Scalar>& b);

// Quaternion addition.
template <typename Scalar>
Quat<Scalar> operator+(const Quat<Scalar>& a, const Quat<Scalar>& b);

// Quaternion multplication.
template <typename Scalar>
Quat<Scalar> operator*(const Quat<Scalar>& a, const Quat<Scalar>& b);

// Quaternian exponential, e ^ x
template <typename Scalar>
Quat<Scalar> Exp(const Quat<Scalar>& x);

// Quaternian logarithm, ln(x)
template <typename Scalar>
Quat<Scalar> Log(const Quat<Scalar>& x);

// Fuzzy comparison between two Quat values.
template <typename Scalar>
bool FuzzyEqual(const Quat<Scalar>& rhs, const Quat<Scalar>& lhs, Scalar epsilon = 0.0001);

//////////////////////////////////////////////////////

// Memory layout is column-major for OpenGL.
// However, the API uses row-major notation. Vector4f vv = (A * B * C).Mul4x4(v), means
// apply transformation C to v then B then A.
// This follows the mathematical convention of using column vectors.
template <typename Scalar>
struct Matrix
{
    // Create a Matrix from three principle axes and a translation.
    static Matrix Axes(const Vector3<Scalar>& xAxis, const Vector3<Scalar>& yAxis, const Vector3<Scalar>& zAxis, const Vector3<Scalar>& trans = Vector3<Scalar>(0,0,0));

    // Create a Matrix from four row vectors.
    static Matrix Rows(const Vector4<Scalar>& row0In, const Vector4<Scalar>& row1In, const Vector4<Scalar>& row2In, const Vector4<Scalar>& row3In);

    // Create a Matrix from a translation.
    static Matrix Trans(const Vector3<Scalar>& trans);

    // Create a scale Matrix.
    static Matrix Scale(const Vector3<Scalar>& scale);

    // Create a uniform scale Matrix.
    static Matrix Scale(Scalar uniformScale);

    // Create a Matrix from a quaternion.
    static Matrix FromQuat(const Quat<Scalar>& q);

    // Create a Matrix from a Quat and a translation.
    static Matrix QuatTrans(const Quat<Scalar>& q, const Vector3<Scalar>& trans);

    // Create a Matrix from a Scale vector, a Quat and a translation.
    static Matrix ScaleQuatTrans(const Vector3<Scalar>& scale, const Quat<Scalar>& rot, const Vector3<Scalar>& trans);

    // Create a Matrix from a rotation represented by an axis and an angle.
    static Matrix AxisAngle(const Vector3<Scalar>& axis, Scalar angle);

    // Create an identity Matrix.
    static Matrix Identity();

    // Create a persective projection Matrix.
    static Matrix Frustum(Scalar fovy, Scalar aspect, Scalar nearVal, Scalar farVal);

    // Create an orthograpic projection Matrix.
    static Matrix Ortho(Scalar left, Scalar right, Scalar bottom, Scalar top, Scalar nearVal, Scalar farVal);

    // Create a look at matrix. (x is forward)
    static Matrix LookAt(const Vector3<Scalar>& eye, const Vector3<Scalar>& target, const Vector3<Scalar>& up);

    // Uninitialized by default.
    Matrix() {}

    // Axes accessors
    Vector3<Scalar> GetXAxis() const;
    Vector3<Scalar> GetYAxis() const;
    Vector3<Scalar> GetZAxis() const;
    Vector3<Scalar> GetTrans() const;

    void SetXAxis(const Vector3<Scalar>& xAxis);
    void SetYAxis(const Vector3<Scalar>& yAxis);
    void SetZAxis(const Vector3<Scalar>& zAxis);
    void SetTrans(const Vector3<Scalar>& trans);

    // Row accessors
    Vector4<Scalar> GetRow(int index) const;
    void SetRow(int index, const Vector4<Scalar>& row);

    // Column accessors
    Vector4<Scalar> GetCol(int index) const;
    void SetCol(int index, const Vector4<Scalar>& col);

    // Element accessors
    const Scalar& Elem(int r, int c) const;
    Scalar& Elem(int r, int c);

    // Multiplies by uniform scale.
    void SetScale(Scalar scale);

    // Multiplies by non-uniform scale.
    void SetScale(const Vector3<Scalar>& scale);

    // Returns the rotation component of this Matrix.
    Quat<Scalar> GetQuat() const;

    // Multiply the 3x3 component of this Matrix with a column vector.
    Vector3<Scalar> Mul3x3(const Vector3<Scalar>& v) const;

    // Multiply the 3x4 component of this Matrix with a column vector. (w component of vector is 1.0)
    Vector3<Scalar> Mul3x4(const Vector3<Scalar>& v) const;

    // Multiply this Matrix with a column vector.
    Vector4<Scalar> Mul4x4(const Vector4<Scalar>& v) const;

    // Returns the transpose of this Matrix
    Matrix Transpose() const;

    // If the 3x3 portion of this Matrix is Orthogonal (i.e. columns are orthogonal unit vectors)
    // this will return the Inverse of that matrix.
    Matrix OrthoInverse() const;

    // Full 4x4 Matrix Inverse, returns Identity if matrix has no inverse.
    Matrix FullInverse() const;

    Vector4<Scalar> col0;
    Vector4<Scalar> col1;
    Vector4<Scalar> col2;
    Vector4<Scalar> col3;
};

typedef Matrix<float> Matrixf;
typedef Matrix<double> Matrixd;

// Matrix addition
template <typename Scalar>
Matrix<Scalar> operator+(const Matrix<Scalar>& a, const Matrix<Scalar>& b);

// Matrix subtraction
template <typename Scalar>
Matrix<Scalar> operator-(const Matrix<Scalar>& a, const Matrix<Scalar>& b);

// Matrix multiplication
template <typename Scalar>
Matrix<Scalar> operator*(const Matrix<Scalar>& a, const Matrix<Scalar>& b);

// Full 4x4 Matrix inverse, returns false if Matrix has no inverse.
template <typename Scalar>
bool FullInverse(const Matrix<Scalar>& m, Matrix<Scalar>& result);

// Print to stdout.
template <typename Scalar>
void PrintMatrix(const Matrix<Scalar>& m);

//////////////////////////////////////////////////////

template <typename Scalar>
struct Complex
{
    // Uninitialized by default.
    Complex() {}

    // Construct from two floats
    Complex(Scalar rIn, Scalar iIn);

    // Construct from a Vector2
    Complex(const Vector2<Scalar>& vector2In);

    // Set from two Scalars
    void Set(Scalar rIn, Scalar iIn);

    // Length
    Scalar Len() const;

    // Square of length
    Scalar LenSq() const;

    // Unit
    Complex Unit() const;

    // Returns a vector with the same direction, but with a Len() <= len.
    Complex MinLen(Scalar len) const;

    Scalar r;
    Scalar i;
};

typedef Complex<float> Complexf;
typedef Complex<double> Complexd;

// Dot product
template <typename Scalar>
Scalar Dot(const Complex<Scalar>& a, const Complex<Scalar>& b);

// Complex conjugate
template <typename Scalar>
Complex<Scalar> operator~(const Complex<Scalar>& a);

// Unary minus.
template <typename Scalar>
Complex<Scalar> operator-(const Complex<Scalar>& a);

// Unary plus.
template <typename Scalar>
Complex<Scalar> operator+(const Complex<Scalar>& a);

// Complex addition.
template <typename Scalar>
Complex<Scalar> operator+(const Complex<Scalar>& a, const Complex<Scalar>& b);

// Complex subtraction.
template <typename Scalar>
Complex<Scalar> operator-(const Complex<Scalar>& a, const Complex<Scalar>& b);

// Complex multiplication.
template <typename Scalar>
Complex<Scalar> operator*(const Complex<Scalar>& a, const Complex<Scalar>& b);

// Multiplication by a real number.
template <typename Scalar>
Complex<Scalar> operator*(Scalar scalar, const Complex<Scalar>& c);

// Multiplication by a real number.
template <typename Scalar>
Complex<Scalar> operator*(const Complex<Scalar>& c, Scalar scalar);

// Complex division.
template <typename Scalar>
Complex<Scalar> operator/(const Complex<Scalar>& a, const Complex<Scalar>& b);

// Complex division by a scalar denominator (x + 0i)
template <typename Scalar>
Complex<Scalar> operator/(const Complex<Scalar>& c, Scalar denominator);

// Complex division with a scalar numerator (x + 0i)
template <typename Scalar>
Complex<Scalar> operator/(Scalar numerator, const Complex<Scalar>& c);

// Square root
template <typename Scalar>
Complex<Scalar> Sqrt(const Complex<Scalar>& z);

// Exponent e ^ z
template <typename Scalar>
Complex<Scalar> Exp(const Complex<Scalar>& z);

// e ^ (0 + xi)
template <typename Scalar>
Complex<Scalar> ExpI(Scalar x);

// Natural Logarithm, ln(z)
template <typename Scalar>
Complex<Scalar> Log(const Complex<Scalar>& z);

// Fuzzy comparison between two Complex values.
template <typename Scalar>
bool FuzzyEqual(const Complex<Scalar>& rhs, const Complex<Scalar>& lhs, Scalar epsilon = 0.0001);

#endif  // #if 0

#ifdef ABACI_IMPLEMENTATION

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define ABACI_PI 3.14159265358979323846f

Scalar DegToRad(Scalar deg) {
  return deg * (ABACI_PI / 180.0f);
}

Scalar RadToDeg(Scalar rad) {
  return rad * (180.0f / M_PI);
}

Scalar Clamp(Scalar value, Scalar min, Scalar max) {
  Scalar result = value;
  if (value > max)
    result = max;
  else if (value < min)
    result = min;
  return result;
}

Scalar LimitPi(Scalar theta) {
  return Mod2Pi(theta + ABACI_PI) - ABACI_PI;
}

Scalar Mod2Pi(Scalar theta) {
  return theta - 2.0f * ABACI_PI * floor(theta / (2.0f * ABACI_PI));
}

bool FuzzyEqual(Scalar lhs, Scalar rhs, Scalar epsilon) {
  return fabs(lhs - rhs) <= epsilon;
}

Scalar Lerp(Scalar a, Scalar b, Scalar t) {
  return a + (b - a) * t;
}

int RandomInt(int min, int max) {
  return min + (rand() % (max - min + 1));
}

Scalar RandomScalar(Scalar min, Scalar max) {
  Scalar t = (Scalar)((rand() % 16127) / 16126.0f);
  return Lerp(min, max, t);
}

Vector2 Vector2FromComplex(Complex c) {
  Vector2 v;
  memcpy(&v, &c, sizeof(Vector2));
}

// returns normalized v
Vector2 Vector2Unit(Vector2 v) {
  return Vector2Scale(v, 1.0f / Vector2Len(v));
}

// returns length of v
Scalar Vector2Len(Vector2 v) {
  return sqrtf(Vector2Dot(v, v));
}

// Returns a vector with the same direction, but with a Len() <= len.
Vector2 Vector2MinLen(Vector2 v, Scalar len) {
  Scalar l = Vector2Len(v);
  if (l > len) {
    return Vector2Scale(v, len / l);
  } else {
    return v;
  }
}

// Generates a random vector on the unit circle.
Vector2 Vector2RandomUnit() {
  Scalar theta = RandomScalar(0.0f, (Scalar)(2.0f * ABACI_PI));
  return (Vector2){cosf(theta), sinf(theta)};
}

// Dot product of two vectors.
Scalar Vector2Dot(Vector2 a, Vector2 b) {
  return a.x * b.x + a.y * b.y;
}

// Linear interpolation between two vectors
Vector2 Vector2Lerp(Vector2 a, const Vector2 b, Scalar t) {
  return Vector2Add(a, Vector2Scale(Vector2Sub(b, a), t));
}

// return -v.
Vector2 Vector2Neg(Vector2 v) {
  return (Vector2){-v.x, -v.y};
}

// Vector subtraction.
Vector2 Vector2Sub(Vector2 a, Vector2 b) {
  return (Vector2){a.x - b.x, a.y - b.y};
}

// Vector addition
Vector2 Vector2Add(Vector2 a, Vector2 b) {
  return (Vector2){a.x + b.x, a.y + b.y};
}

// Multplies all elements of a vector by a scalar.
Vector2 Vector2Scale(Vector2 v, Scalar s) {
  return (Vector2){v.x * s, v.y * s};
}

// Vector component-wise multiplication
Vector2 Vector2Mul(Vector2 a, Vector2 b) {
  return (Vector2){a.x * b.x, a.y * b.y};
}

// Vector component-wise division
Vector2 Vector2Div(Vector2 a, Vector2 b) {
  return (Vector2){a.x / b.x, a.y / b.y};
}

bool Vector2FuzzyEqual(Vector2 a, Vector2 b, Scalar epsilon) {
  return FuzzyEqual(a.x, b.x, epsilon) && FuzzyEqual(a.y, b.y, epsilon);
}

Complex ComplexFromVector2(Vector2 v) {
  Complex c;
  memcpy(&c, &v, sizeof(Complex));
}

Complex ComplexUnit(Complex c) {
  return ComplexScale(c, 1.0f / ComplexLen(c));
}

Scalar ComplexLen(Complex c) {
  return sqrtf(ComplexDot(c, c));
}

// Returns a vector with the same direction, but with a Len() <= len.
Complex ComplexMinLen(Complex c, Scalar len) {
  Scalar l = ComplexLen(c);
  if (l > len) {
    return ComplexScale(c, len / l);
  } else {
    return c;
  }
}

// Generates a random complex number of unit length
Complex ComplexRandomUnit() {
  Scalar theta = RandomScalar(0.0f, (Scalar)(2.0f * ABACI_PI));
  return (Complex){cosf(theta), sinf(theta)};
}

Scalar ComplexDot(Complex a, Complex b) {
  return a.r * b.r + a.i * b.i;
}

// Linear interpolation between two vectors
Complex ComplexLerp(Complex a, const Complex b, Scalar t) {
  return ComplexAdd(a, ComplexScale(ComplexSub(b, a), t));
}

Complex ComplexNeg(Complex c) {
  return (Complex){-c.r, -c.i};
}

Complex ComplexAdd(Complex a, Complex b) {
  return (Complex){a.r + b.r, a.i + b.i};
}

Complex ComplexSub(Complex a, Complex b) {
  return (Complex){a.r - b.r, a.i - b.i};
}

Complex ComplexScale(Complex c, Scalar s) {
  return (Complex){c.r * s, c.i * s};
}

Complex ComplexMul(Complex a, Complex b) {
  Scalar aa = a.r;
  Scalar bb = a.i;
  Scalar cc = b.r;
  Scalar dd = b.i;
  Scalar a_c = aa * cc;
  Scalar b_d = bb * dd;
  return (Complex){a_c - b_d, (aa + bb) * (cc + dd) - a_c - b_d};
}

Complex ComplexDiv(Complex a, Complex b) {
  Scalar aa = a.r;
  Scalar bb = a.i;
  Scalar cc = b.r;
  Scalar dd = b.i;
  Scalar denom = cc * cc + dd * dd;
  return (Complex){(aa * cc + bb * dd) / denom, (bb * cc - aa * dd) / denom};
}

Complex ComplexConj(Complex c) {
  return (Complex){c.r, -c.i};
}

// Square root
Complex ComplexSqrt(Complex c) {
  Scalar x = c.r;
  Scalar y = c.i;

  if (x == 0.0f) {
    Scalar t = sqrtf(fabs(y) / 2);
    return (Complex){t, y < 0.0f ? -t : t};
  } else {
    Scalar t = sqrtf(2.0f * (ComplexLen(c) + fabs(x)));
    Scalar u = t / 2;
    return x > 0.0f ? (Complex){u, y / t} : (Complex){fabs(y) / t, y < 0.0f ? -u : u};
  }
}

// Exponent e ^ z
Complex ComplexExp(Complex c) {
  Scalar e = expf(c.r);
  return (Complex){e * cosf(c.i), e * sinf(c.i)};
}

// e ^ (0 + xi)
Complex ComplexExpI(Scalar s) {
  return (Complex){cosf(s), sinf(s)};
}

// Natural Logarithm, ln(z)
Complex ComplexLog(Complex c) {
  return (Complex){log(ComplexLen(c)), atan2f(c.i, c.r)};
}

bool ComplexFuzzyEqual(Complex a, Complex b, Scalar epsilon) {
  return (FuzzyEqual(a.r, b.r, epsilon) &&
          FuzzyEqual(a.i, b.i, epsilon));
}

#endif  // ABACI_IMPLMENTATION

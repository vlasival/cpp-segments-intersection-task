#include <algorithm>
#include <cmath>
#include <iostream>

constexpr double kEps = 1e-9;

bool IsZeroLengthSquared(double value) {
    return value <= kEps * kEps;
}

bool IsInSegmentParameter(double value) {
    return value >= -kEps && value <= 1.0 + kEps;
}

struct Vector3D {
    double X{};
    double Y{};
    double Z{};

    Vector3D operator+(const Vector3D& other) const {
        return {X + other.X, Y + other.Y, Z + other.Z};
    }

    Vector3D operator-(const Vector3D& other) const {
        return {X - other.X, Y - other.Y, Z - other.Z};
    }

    Vector3D operator*(double value) const {
        return {X * value, Y * value, Z * value};
    }

    double ScalarMultiplication(const Vector3D& other) const {
        return X * other.X + Y * other.Y + Z * other.Z;
    }

    Vector3D VectorMultiplication(const Vector3D& other) const {
        return {
            Y * other.Z - Z * other.Y,
            Z * other.X - X * other.Z,
            X * other.Y - Y * other.X,
        };
    }

    double LengthSquared() const {
        return ScalarMultiplication(*this);
    }
};

struct Segment3D {
    Vector3D start;
    Vector3D end;

    Vector3D Direction() const {
        return end - start;
    }

    Vector3D PointAt(double parameter) const {
        return start + Direction() * parameter;
    }
};

enum class IntersectionType {
    None,
    Point,
    Overlap,
};

struct IntersectionResult {
    IntersectionType type{IntersectionType::None};
    Vector3D point;
    Segment3D overlap;
};

struct TestCase {
    const char* name;
    Segment3D first;
    Segment3D second;
    IntersectionType expected_type;
};

struct ClosestPointsEquationCoefficients {
    double a{};
    double b{};
    double c{};
    double d{};
    double e{};
};

struct SegmentParameters {
    double first{};
    double second{};
};

bool AreSamePoints(const Vector3D& first, const Vector3D& second) {
    return (first - second).LengthSquared() <= kEps * kEps;
}

bool ContainsPoint(const Segment3D& segment, const Vector3D& point) {
    const Vector3D direction = segment.Direction();
    const double length_squared = direction.LengthSquared();

    // Если отрезок - точка
    if (IsZeroLengthSquared(length_squared)) {
        return AreSamePoints(segment.start, point);
    }

    // Если точка не лежит на одной прямой с отрезком
    const Vector3D to_point = point - segment.start;
    if (to_point.VectorMultiplication(direction).LengthSquared() > kEps * kEps * length_squared) {
        return false;
    }

    // Проверяем, что проекция точки на отрезок лежит в пределах отрезка.
    const double projection = to_point.ScalarMultiplication(direction);
    return projection >= -kEps && projection <= length_squared + kEps;
}

// Параметр проекции точки на прямую, заданную отрезком.
double ProjectionParameter(const Segment3D& segment, const Vector3D& point) {
    const Vector3D direction = segment.Direction();
    return (point - segment.start).ScalarMultiplication(direction) / direction.LengthSquared();
}

IntersectionResult MakePointIntersection(const Vector3D& point) {
    return {IntersectionType::Point, point, {}};
}

IntersectionResult MakeNoIntersection() {
    return {};
}

bool AreDirectionsParallel(
    const Vector3D& first_direction,
    const Vector3D& second_direction
) {
    const Vector3D direction_cross = first_direction.VectorMultiplication(second_direction);
    return direction_cross.LengthSquared() <=
        kEps * kEps *
        first_direction.LengthSquared() *
        second_direction.LengthSquared();
}

// Считаем коэффициенты системы для ближайших точек на двух прямых.
ClosestPointsEquationCoefficients CalculateClosestPointsEquationCoefficients(
    const Segment3D& first,
    const Segment3D& second
) {
    const Vector3D first_direction = first.Direction();
    const Vector3D second_direction = second.Direction();
    const Vector3D starts_delta = first.start - second.start;

    return {
        first_direction.ScalarMultiplication(first_direction),
        first_direction.ScalarMultiplication(second_direction),
        second_direction.ScalarMultiplication(second_direction),
        first_direction.ScalarMultiplication(starts_delta),
        second_direction.ScalarMultiplication(starts_delta),
    };
}

// Определитель системы; если он близок к нулю, направления параллельны.
double CalculateCramerDenominator(
    const ClosestPointsEquationCoefficients& coefficients
) {
    return coefficients.a * coefficients.c - coefficients.b * coefficients.b;
}

// Решаем систему для параметров t и u по правилу Крамера.
SegmentParameters SolveClosestPointsEquationByCramer(
    const ClosestPointsEquationCoefficients& coefficients
) {
    const double denominator = CalculateCramerDenominator(coefficients);

    return {
        (coefficients.b * coefficients.e - coefficients.c * coefficients.d) / denominator,
        (coefficients.a * coefficients.e - coefficients.b * coefficients.d) / denominator,
    };
}

IntersectionResult IntersectParallelSegments(
    const Segment3D& first,
    const Segment3D& second
) {
    const Vector3D first_direction = first.Direction();
    const Vector3D between_starts = second.start - first.start;

    // Параллельные отрезки пересекаются только если они лежат на одной прямой
    // проверяется нулевым векторным произведением между направлением отрезка
    // и вектором между их началами.
    if (between_starts.VectorMultiplication(first_direction).LengthSquared() >
        kEps * kEps * first_direction.LengthSquared()) {
        return MakeNoIntersection();
    }

    // Проецируем второй отрезок на первый и пересекаем два интервала параметров.
    double second_start_parameter = ProjectionParameter(first, second.start);
    double second_end_parameter = ProjectionParameter(first, second.end);
    if (second_start_parameter > second_end_parameter) {
        std::swap(second_start_parameter, second_end_parameter);
    }

    const double overlap_start_parameter = std::max(0.0, second_start_parameter);
    const double overlap_end_parameter = std::min(1.0, second_end_parameter);

    if (overlap_end_parameter < overlap_start_parameter - kEps) {
        return MakeNoIntersection();
    }

    // Если отрезки пересекаются в одной точке, возвращаем точку, а не перекрытие.
    if (std::abs(overlap_end_parameter - overlap_start_parameter) <= kEps) {
        return MakePointIntersection(first.PointAt(overlap_start_parameter));
    }

    return {
        IntersectionType::Overlap,
        {},
        {first.PointAt(overlap_start_parameter), first.PointAt(overlap_end_parameter)},
    };
}

IntersectionResult Intersect(const Segment3D& first, const Segment3D& second) {
    const Vector3D first_direction = first.Direction();
    const Vector3D second_direction = second.Direction();
    const double first_length_squared = first_direction.LengthSquared();
    const double second_length_squared = second_direction.LengthSquared();

    // Рассматриваем случаи:

    // Оба отрезка - точки.
    if (IsZeroLengthSquared(first_length_squared) &&
        IsZeroLengthSquared(second_length_squared)) {
        return AreSamePoints(first.start, second.start)
            ? MakePointIntersection(first.start)
            : MakeNoIntersection();
    }

    // Один - точка, другой - отрезок.
    if (IsZeroLengthSquared(first_length_squared)) {
        return ContainsPoint(second, first.start)
            ? MakePointIntersection(first.start)
            : MakeNoIntersection();
    }

    if (IsZeroLengthSquared(second_length_squared)) {
        return ContainsPoint(first, second.start)
            ? MakePointIntersection(second.start)
            : MakeNoIntersection();
    }

    // Нулевое векторное произведение направлений означает, что направления параллельны.
    if (AreDirectionsParallel(first_direction, second_direction)) {
        return IntersectParallelSegments(first, second);
    }

    // Для непараллельных прямых ищем параметры ближайших точек.
    const ClosestPointsEquationCoefficients coefficients =
        CalculateClosestPointsEquationCoefficients(first, second);
    const SegmentParameters parameters =
        SolveClosestPointsEquationByCramer(coefficients);

    // Если параметр не попал в [0, 1], точка лежит вне одного из отрезков.
    if (!IsInSegmentParameter(parameters.first) ||
        !IsInSegmentParameter(parameters.second)) {
        return MakeNoIntersection();
    }

    const Vector3D first_point = first.PointAt(parameters.first);
    const Vector3D second_point = second.PointAt(parameters.second);
    // В 3D прямые могут быть скрещивающимися, поэтому сравниваем сами точки.
    return AreSamePoints(first_point, second_point)
        ? MakePointIntersection(first_point)
        : MakeNoIntersection();
}

void PrintVector(const Vector3D& vector) {
    std::cout << '(' << vector.X << ", " << vector.Y << ", " << vector.Z << ')';
}

void PrintSegment(const Segment3D& segment) {
    PrintVector(segment.start);
    std::cout << " -> ";
    PrintVector(segment.end);
}

void PrintIntersectionResult(const IntersectionResult& result) {
    switch (result.type) {
        case IntersectionType::Point:
            std::cout << "intersection point ";
            PrintVector(result.point);
            break;

        case IntersectionType::Overlap:
            std::cout << "overlap ";
            PrintSegment(result.overlap);
            break;

        case IntersectionType::None:
            std::cout << "no intersection";
            break;
    }
}

int main() {
    const TestCase tests[] = {
        {
            "same degenerate points",
            {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}},
            {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}},
            IntersectionType::Point,
        },
        {
            "different degenerate points",
            {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},
            {{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            IntersectionType::None,
        },
        {
            "point lies on segment",
            {{0.5, 0.0, 0.0}, {0.5, 0.0, 0.0}},
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            IntersectionType::Point,
        },
        {
            "point outside segment",
            {{2.0, 0.0, 0.0}, {2.0, 0.0, 0.0}},
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            IntersectionType::None,
        },
        {
            "perpendicular segments intersect",
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{0.5, -1.0, 0.0}, {0.5, 1.0, 0.0}},
            IntersectionType::Point,
        },
        {
            "segments touch at endpoint",
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}},
            IntersectionType::Point,
        },
        {
            "non-parallel skew segments",
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{0.5, -1.0, 1.0}, {0.5, 1.0, 1.0}},
            IntersectionType::None,
        },
        {
            "parallel non-intersecting segments",
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}},
            IntersectionType::None,
        },
        {
            "collinear overlapping segments",
            {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}},
            {{1.0, 0.0, 0.0}, {3.0, 0.0, 0.0}},
            IntersectionType::Overlap,
        },
        {
            "collinear separated segments",
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
            {{2.0, 0.0, 0.0}, {3.0, 0.0, 0.0}},
            IntersectionType::None,
        },
    };

    int test_number = 1;
    for (const TestCase& test : tests) {
        const IntersectionResult result = Intersect(test.first, test.second);

        std::cout << "Test " << test_number << ": " << test.name << '\n';
        std::cout << "  first segment: ";
        PrintSegment(test.first);
        std::cout << '\n';

        std::cout << "  second segment: ";
        PrintSegment(test.second);
        std::cout << '\n';

        std::cout << "  first direction: ";
        PrintVector(test.first.Direction());
        std::cout << '\n';

        std::cout << "  second direction: ";
        PrintVector(test.second.Direction());
        std::cout << '\n';

        std::cout << "  result: ";
        PrintIntersectionResult(result);
        std::cout << "\n\n";

        if (result.type != test.expected_type) {
            return test_number;
        }

        ++test_number;
    }

    return 0;
}

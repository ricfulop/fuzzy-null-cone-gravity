// Exact integer enumeration on the frozen even-M lattice. Input is one mirror.
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128;
using Flux = std::array<Integer, 5>;
using Matrix = std::array<std::array<Integer, 4>, 4>;
using Tensor = std::array<std::array<Flux, 4>, 4>;

Integer minor3(const Matrix& n, int row, int col) {
    std::array<Integer, 9> a{};
    int t = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (i != row && j != col) a[t++] = n[i][j];
    return a[0]*(a[4]*a[8]-a[5]*a[7]) - a[1]*(a[3]*a[8]-a[5]*a[6])
         + a[2]*(a[3]*a[7]-a[4]*a[6]);
}

struct Search {
    Integer m_bound, m_norm1, k_bound, k_norm2, q_max;
    Tensor cubic{};
    Flux c2{};
    std::array<Flux,4> conifold_cubic{};
    std::vector<Flux> effective;
    std::uint64_t m_box = 0, m_shift = 0, m_invertible = 0, pairs = 0;
    std::uint64_t cone_rejects = 0, throat_rejects = 0;

    void emit(const Flux& m, Flux& k, Integer bulk_sq,
              const Matrix& adj, Integer determinant, const Flux& conifold_row) {
        const Integer bulk_dot = std::inner_product(m.begin()+1, m.end(), k.begin()+1, Integer{0});
        const Integer sign = determinant > 0 ? 1 : -1;
        const Integer denominator = sign*determinant;
        Flux pnum{};
        for (int i = 0; i < 4; ++i)
            pnum[i+1] = sign*std::inner_product(adj[i].begin(),adj[i].end(),k.begin()+1,Integer{0});
        bool positive = true;
        for (const auto& normal : effective) {
            if (std::inner_product(normal.begin(),normal.end(),pnum.begin(),Integer{0}) <= 0) {
                positive = false;
                break;
            }
        }
        const auto np0 = std::inner_product(conifold_row.begin(),conifold_row.end(),pnum.begin(),Wide{0});
        const auto bulk_twice_q = -(m[0]*np0 + Wide(bulk_dot)*denominator);
        for (Integer k0 = -k_bound; k0 <= k_bound; ++k0) {
            const Integer twice_q = -(m[0]*k0 + bulk_dot);
            if (k0*k0 + bulk_sq > k_norm2 || twice_q <= 0 || twice_q > 2*q_max)
                continue;
            ++pairs;
            if (!positive) {
                ++cone_rejects;
                continue;
            }
            if (bulk_twice_q <= 0 || np0 <= Wide(k0)*denominator) {
                ++throat_rejects;
                continue;
            }
            k[0] = k0;
            for (Integer value : m) std::cout << value << ' ';
            for (int i = 0; i < 5; ++i) std::cout << k[i] << (i == 4 ? '\n' : ' ');
        }
    }

    void roots(const Flux& m, Flux& k, Integer bulk_sq, const Matrix& adj,
               Integer determinant, const Flux& conifold_row,
               Integer coefficient, Integer cross, Integer constant) {
        auto accept = [&](Integer v) {
            if (std::abs(v) <= k_bound && bulk_sq+v*v <= k_norm2
                && (bulk_sq+v*v) > 0) {
                k[4] = v;
                emit(m, k, bulk_sq+v*v, adj, determinant, conifold_row);
            }
        };
        if (coefficient == 0) {
            if (cross != 0) {
                if (constant % (2*cross) == 0) accept(-constant/(2*cross));
            } else if (constant == 0) {
                for (Integer v = -k_bound; v <= k_bound; ++v) accept(v);
            }
            return;
        }
        const Wide discriminant = Wide(cross)*cross - Wide(coefficient)*constant;
        if (discriminant < 0) return;
        const auto residue = discriminant % 16;
        if (residue != 0 && residue != 1 && residue != 4 && residue != 9) return;
        auto root = static_cast<Integer>(std::sqrt(static_cast<double>(discriminant)));
        while (Wide(root)*root > discriminant) --root;
        while (Wide(root+1)*(root+1) <= discriminant) ++root;
        if (Wide(root)*root != discriminant) return;
        if ((-cross-root) % coefficient == 0) accept((-cross-root)/coefficient);
        if (root && (-cross+root) % coefficient == 0) accept((-cross+root)/coefficient);
    }

    void bulk(const Flux& m) {
        ++m_box;
        if (std::inner_product(c2.begin(), c2.end(), m.begin(), Integer{0}) % 24) return;
        ++m_shift;
        Matrix n{}, a{};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                n[i][j] = std::inner_product(cubic[i][j].begin(), cubic[i][j].end(),
                                             m.begin(), Integer{0});
        // Loose checked bound. Cofactors are <= 6*4000^3. The K bounds
        // below make the determinant fit in int64. The discriminant uses
        // 128-bit intermediates; its root fits in int64.
        for (const auto& row : n)
            for (Integer v : row)
                if (std::abs(v) > 4000) throw std::runtime_error("N arithmetic bound");
        for (int i = 0; i < 4; ++i)
            for (int j = i; j < 4; ++j)
                a[i][j] = a[j][i] = ((i+j)%2 ? -1 : 1)*minor3(n,i,j);
        Integer determinant = std::inner_product(n[0].begin(), n[0].end(), a[0].begin(), Integer{0});
        if (!determinant) return;
        ++m_invertible;
        Integer common = 0;
        for (const auto& row : a)
            for (Integer v : row) common = std::gcd(common,v);
        for (auto& row : a)
            for (Integer& v : row) v /= common;
        determinant /= common;
        Flux conifold_row{};
        for (int j = 0; j < 4; ++j) {
            const auto& row = conifold_cubic[j];
            conifold_row[j+1] = std::inner_product(row.begin(),row.end(),m.begin(),Integer{0});
            if (std::abs(conifold_row[j+1]) > 4000)
                throw std::runtime_error("conifold matrix arithmetic bound");
        }

        Flux k{};
        for (k[1] = -k_bound; k[1] <= k_bound; ++k[1])
            for (k[2] = -k_bound; k[2] <= k_bound; ++k[2]) {
                const auto partial_sq = k[1]*k[1] + k[2]*k[2];
                const auto partial_constant = a[0][0]*k[1]*k[1] + a[1][1]*k[2]*k[2]
                                            + 2*a[0][1]*k[1]*k[2];
                for (k[3] = -k_bound; k[3] <= k_bound; ++k[3]) {
                    auto bulk_sq = partial_sq + k[3]*k[3];
                    if (bulk_sq > k_norm2) continue;
                    const auto cross = a[0][3]*k[1]+a[1][3]*k[2]+a[2][3]*k[3];
                    const auto constant = partial_constant + a[2][2]*k[3]*k[3]
                                        + 2*k[3]*(a[0][2]*k[1]+a[1][2]*k[2]);
                    roots(m,k,bulk_sq,a,determinant,conifold_row,a[3][3],cross,constant);
                }
            }
    }

    void run() {
        if (!(0 < m_bound && m_bound <= 32 && 0 < k_bound && k_bound <= 5))
            throw std::runtime_error("search bounds exceed integer kernel limits");
        Flux m{};
        for (m[0] = 2; m[0] <= m_bound; m[0] += 2)
            for (m[1] = -m_bound; m[1] <= m_bound; m[1] += 2)
                for (m[2] = -m_bound; m[2] <= m_bound; m[2] += 2)
                    for (m[3] = -m_bound; m[3] <= m_bound; m[3] += 2)
                        for (m[4] = -m_bound; m[4] <= m_bound; m[4] += 2) {
                            Integer norm = 0;
                            for (auto v : m) norm += std::abs(v);
                            if (norm <= m_norm1) bulk(m);
                        }
        std::cerr << m_box << ' ' << m_shift << ' ' << m_invertible << ' ' << pairs
                  << ' ' << cone_rejects << ' ' << throat_rejects << '\n';
    }
};

int main() {
    Search search;
    std::cin >> search.m_bound >> search.m_norm1 >> search.k_bound >> search.k_norm2
             >> search.q_max;
    for (auto& row : search.cubic)
        for (auto& item : row)
            for (auto& entry : item) std::cin >> entry;
    for (auto& entry : search.c2) std::cin >> entry;
    for (auto& row : search.conifold_cubic)
        for (auto& entry : row) std::cin >> entry;
    std::size_t normals = 0;
    std::cin >> normals;
    search.effective.resize(normals);
    for (auto& row : search.effective)
        for (auto& v : row) {
            std::cin >> v;
            if (std::abs(v) > 1000) throw std::runtime_error("curve arithmetic bound");
        }
    if (!std::cin) return 2;
    search.run();
}

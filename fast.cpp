// g++ fast.cpp -ggdb -o fast && ipython -- algo.py -i 0 0.05 fast input/jee4_100_40.pk
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <vector>
using namespace std;

vector<double> P, Q, T;
vector<int> gender;
vector< vector<int> > limits;
int n, groups;
double epsilon;

void read_input() {
    assert(scanf("%i %i %lf", &n, &groups, &epsilon) == 3);

    limits.resize(groups, vector<int>(n));
    gender.resize(n);
    P.resize(n);
    Q.resize(n);
    T.resize(n);

    for (int i = 0; i < n; ++i) scanf("%i", &gender[i]);
    for (int g = 0; g < groups; ++g)
        for (int i = 0; i < n; ++i) scanf("%i", &limits[g][i]);

    for (int i = 0; i < n; ++i) scanf("%lf", &P[i]);
    for (int i = 0; i < n; ++i) scanf("%lf", &Q[i]);
    for (int i = 0; i < n; ++i) scanf("%lf", &T[i]);
}


template <typename T>
vector<int> argsort(const vector<T> &v) {
  // initialize original index locations
  vector<int> idx(v.size());
  iota(idx.begin(), idx.end(), 0);

  // sort indexes based on comparing values in v
  // using std::stable_sort instead of std::sort
  // to avoid unnecessary index re-orderings
  // when v contains elements of equal values
  stable_sort(idx.begin(), idx.end(),
       [&v](int i1, int i2) {return v[i1] < v[i2];});

  return idx;
}

vector<double> utils(const vector<int>& sol) {
    vector<double> ret(n);
    for (int i = 0; i < n; ++i) {
        int v = sol[i];
        ret[i] = (P[i] - Q[v]) / T[v];
    }
    return ret;
}

vector<double> cum_util(const vector< vector<int> >& sols, const vector<double>& weights) {
    vector<double> ret(n);
    for (int i = 0; i < sols.size(); ++i) {
        auto r = utils(sols[i]);
        for (int j = 0; j < n; ++j)
            ret[j] += r[j] * weights[i];
    }
    return ret;
}

vector<int> good_order(const vector<double>& w) {
    auto w2(w);
    reverse(w2.begin(), w2.end());
    for (int i = 0; i < n; ++i) w2[i] = -w2[i];
    vector<int> users = argsort(w2);
    for (int i = 0; i < n; ++i) users[i] = n - 1 - users[i];
    for (int i = 1; i < n; ++i)
        assert( w[ users[i] ] < w[ users[i - 1] ] or w[ users[i] ] == w[ users[i-1] ] and users[i] < users[i - 1] );
    return users;
}

vector<int> oracle(const vector<double>& w) {
    int n = w.size();
    auto users = good_order(w);
    vector<int> num(groups), perm(n);
    for (int i = 0; i < n; ++i) {
        int best = -1;
        for (int u: users)
            if (num[ gender[u] ] < limits[gender[i]][i]) {
                best = u;
                break;
            }
        assert(best >= 0);
        ++num[ gender[best] ];

        vector<int> u2;
        for (int u: users) if (u != best) u2.push_back(u);
        users.swap(u2);
        perm[i] = best;
    }
    return perm;
}

void print(const vector<int>& v) {
    for (int i = 0; i < v.size(); ++i) printf("%i ", v[i]);
    printf("\n");
}

void solve() {
    vector< vector<int> > sols;
    vector<double> weights;
    vector<double> lamb;
    vector<int> K;

    lamb.resize(n);
    int block = 0, itern = 0, stupid_its = 0;
    double CU = 0, T = 0;
    while (K.size() != n) {
        vector<double> alpha(lamb);
        for (int x: K) alpha[x] -= epsilon;

        auto A = cum_util(sols, weights); for (int i = 0; i < n; ++i) A[i] -= alpha[i] * T;
        for (int i = 0; i < n; ++i) w[i] = exp(-epsilon / 2 * A[i]);
        if (T == 0) for (int i = 0; i < n; ++i) w[i] = -i;
        auto S = oracle(w);

        print(S);

        auto uS = utils(S); for (int u = u; u < n; ++u) uS[u] -= alpha[u];
        double m = 0; for (int x: uS) m = max(m, fabs(x));
        double t = 0.5 / m;
        printf("t = %lf\n", t);

        sols.push_back(S);
        weights.push_back(t);
        T = accumulate(weights.begin(), wegihts.end(), 0);
        ++itern;

        // Magic optimization
        order = good_order(w);
        vector<int> X(n); for (int i = 0; i < n; ++i) X[i] = uS[ order[i] ];
        double cumsum = 0, best = 1e300;
        int best_len;
        for (int t = 1; t <= n; ++t) {
            cumsum += X[t - 1];
            if (cumsum / t <= best) {
                best = cumsum / t;
                best_len = t;
            }
        }
        vector<double> new_w(n); for (int i = 0; i < best_len; ++i) new_w[ order[i] ] = 1.0;
        w.swap(new_w);

        auto A = cum_util(sols, weights); for (int i = 0; i < n; ++i) A[i] -= alpha[i] * T;
    }
}

int main(int argc, char* argv[]) {
    read_input();
    solve();
    return 0;
}

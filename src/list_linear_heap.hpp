#pragma once

#include <algorithm>
#include <cassert>
#include <vector>

namespace unified {

// Uses kPlexT's ListLinearHeap ordering: one list per degree, with insertion at the head.
class ListLinearHeap {
public:
    void build(const std::vector<int>& degrees)
    {
        size_ = static_cast<int>(degrees.size());
        min_degree_ = size_;
        heads_.assign(size_, none);
        links_.resize(size_);
        for (int u = 0; u < size_; ++u) insert(u, degrees[u]);
    }

    bool empty() const { return size_ == 0; }
    int size() const { return size_; }

    int minimum()
    {
        assert(!empty());
        while (heads_[min_degree_] == none) ++min_degree_;
        return heads_[min_degree_];
    }

    void popMinimum()
    {
        const int u = minimum();
        remove(u, min_degree_);
        --size_;
    }

    // The caller supplies the current degree and applies the same decrement to its degree array.
    void degreeDecreased(int u, int degree)
    {
        assert(degree > 0);
        remove(u, degree);
        insert(u, degree - 1);
    }

private:
    static constexpr int none = -1;

    struct Links {
        int previous;
        int next;
    };

    void insert(int u, int degree)
    {
        int& head = heads_[degree];
        links_[u] = {none, head};
        if (head != none) links_[head].previous = u;
        head = u;
        min_degree_ = std::min(min_degree_, degree);
    }

    void remove(int u, int degree)
    {
        const auto [previous, next] = links_[u];
        if (previous == none) heads_[degree] = next;
        else links_[previous].next = next;
        if (next != none) links_[next].previous = previous;
    }

    std::vector<int> heads_;
    std::vector<Links> links_;
    int size_ = 0;
    int min_degree_ = 0;
};

} // namespace unified

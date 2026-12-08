#pragma once

#include <concepts>
#include <charconv>
#include <cstddef>
#include <exception>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>

#include <Eigen/Dense>

#include <controlpp/Storage.hpp>
#include <controlpp/Vector.hpp>

namespace controlpp{

    template<class T=double, auto Storage=controlpp::Dynamic>
    class NewPolynom;

    // Non-owning views are invalidated when the polynomial reallocates or is destroyed.
    template<class T, bool IsConst>
    class BasicNewPolynomView
    {
    public:
        using value_type = T;
        using size_type = std::size_t;
        using pointer = std::conditional_t<IsConst, const T*, T*>;
        using reference = std::conditional_t<IsConst, const T&, T&>;
        using iterator = pointer;
        using const_iterator = const T*;
        using reverse_iterator = std::reverse_iterator<iterator>;
        using const_reverse_iterator = std::reverse_iterator<const_iterator>;
        using vector_type = Eigen::Matrix<T, Eigen::Dynamic, 1>;
        using map_type = std::conditional_t<
            IsConst,
            Eigen::Map<const vector_type>,
            Eigen::Map<vector_type>>;

    private:
        pointer data_ = nullptr;
        size_type size_ = 0;

    public:
        BasicNewPolynomView() = default;

        BasicNewPolynomView(pointer data, size_type size) noexcept
            : data_(data)
            , size_(size)
        {
        }

        template<auto Storage>
        requires(!IsConst)
        BasicNewPolynomView(NewPolynom<T, Storage>& polynomial) noexcept;

        template<auto Storage>
        requires(IsConst)
        BasicNewPolynomView(const NewPolynom<T, Storage>& polynomial) noexcept;

        template<auto Storage>
        requires(IsConst)
        BasicNewPolynomView(NewPolynom<T, Storage>&&) = delete;

        template<auto Storage>
        requires(IsConst)
        BasicNewPolynomView(const NewPolynom<T, Storage>&&) = delete;

        template<bool OtherConst>
        requires(IsConst && !OtherConst)
        BasicNewPolynomView(
            const BasicNewPolynomView<T, OtherConst>& other) noexcept
            : data_(other.data())
            , size_(other.size())
        {
        }

        size_type size() const noexcept
        {
            return size_;
        }

        bool empty() const noexcept
        {
            return size_ == 0;
        }

        pointer data() const noexcept
        {
            return data_;
        }

        reference operator[](size_type index) const noexcept
        {
            return data_[index];
        }

        reference at(size_type index) const
        {
            if (index >= size_)
            {
                throw std::out_of_range(
                    "Controlpp: Polynomial view index out of range");
            }
            return data_[index];
        }

        iterator begin() const noexcept
        {
            return data_;
        }

        iterator end() const noexcept
        {
            return size_ == 0 ? data_ : data_ + size_;
        }

        const_iterator cbegin() const noexcept
        {
            return data_;
        }

        const_iterator cend() const noexcept
        {
            return size_ == 0 ? data_ : data_ + size_;
        }

        reverse_iterator rbegin() const noexcept
        {
            return reverse_iterator(end());
        }

        reverse_iterator rend() const noexcept
        {
            return reverse_iterator(begin());
        }

        const_reverse_iterator crbegin() const noexcept
        {
            return const_reverse_iterator(cend());
        }

        const_reverse_iterator crend() const noexcept
        {
            return const_reverse_iterator(cbegin());
        }

        map_type vector() const
        {
            return map_type(data_, static_cast<Eigen::Index>(size_));
        }

        size_type order() const noexcept
        {
            if (size_ == 0)
            {
                return 0;
            }

            size_type index = size_ - 1;
            while (index > 0 && data_[index] == T{})
            {
                --index;
            }
            return index;
        }

        template<class U>
        auto eval(const U& x) const -> decltype(T{} * x + T{})
        {
            using result_type = decltype(T{} * x + T{});
            result_type result{};
            for (size_type i = size_; i > 0; --i)
            {
                result = result * x + data_[i - 1];
            }
            return result;
        }

        template<class U>
        auto operator()(const U& x) const -> decltype(this->eval(x))
        {
            return eval(x);
        }
    };

    template<class T>
    using NewPolynomView = BasicNewPolynomView<T, false>;

    template<class T>
    using ConstNewPolynomView = BasicNewPolynomView<T, true>;


    /**
     * @brief Polynom
     * 
     * Examples:
     * @code{.cpp}
     *  using namespace controlpp;
     *  Polynom<double, 3> p1; // polynom with 3 statically allocated coefficients grows with operations like multiplications
     *  Polynom<double, 3> p2; // polynomial with 3 statically allocated coefficients
     *  Polynom<double, Bounded<4>> p3;// polynom with 4 statically allocated coefficients, does not grow with operations
     *  Polynom<double, Dynamic>
     * @endcode
     * 
     */
    template<class T, auto Storage>
    class NewPolynom{
        public:
            using value_type = T;
            using vector_type = controlpp::Vector<T, Storage>;
            using size_type = std::size_t;
            using iterator = T*;
            using const_iterator = const T*;
            using reverse_iterator = std::reverse_iterator<iterator>;
            using const_reverse_iterator = std::reverse_iterator<const_iterator>;

        private:

            vector_type vector_;
        public:

            NewPolynom(){
                this->vector_.setZero();
            };

            template<std::convertible_to<T> U>
            NewPolynom(const std::initializer_list<U>& ilist){
                this->assign(ilist);
            }

            template<std::convertible_to<T> U>
            NewPolynom(const U* data, std::size_t size){
                this->assign(data, size);
            }

            template<std::ranges::input_range R>
            requires(!std::is_array_v<std::remove_cvref_t<R>>)
            NewPolynom(R&& range){this->assign(range);}

            template<std::size_t Count>
            NewPolynom(const T (&values)[Count]){this->assign(values);}

            template<class U, int Rows, int Cols>
            requires(Rows == 1 || Cols == 1)
            NewPolynom(const Eigen::Matrix<U, Rows, Cols>& values){this->assign(values);};


            template<std::convertible_to<T> U>
            NewPolynom& operator=(const std::initializer_list<U>& ilist){
                this->assign(ilist);
                return *this;
            }

            template<std::convertible_to<T> U>
            void assign(const std::initializer_list<U>& ilist){
                this->assign(ilist.begin(), ilist.end());
            }

            template<std::convertible_to<T> U>
            void assign(const U* data, std::size_t size){
                this->resize(size);
                std::size_t i = 0;
                for(; (i != this->size()) && (i != size); ++i){
                    this->at(i) = data[i];
                }
                for(; (i != this->size()); ++i){
                    this->at(i) = T(0);
                }
            }

            template<class Itr>
            void assign(Itr first, Itr last){
                this->resize(std::distance(first, last));
                auto this_itr = this->begin();
                for(; (first != last) && (this_itr != this->end()); ++this_itr, (void)++first){
                    *this_itr = *first;
                }
                for(; (this_itr != this->end()); ++this_itr){
                    *this_itr = T(0);
                }
            }

            template<std::ranges::input_range R>
            requires(!std::is_array_v<std::remove_cvref_t<R>>)
            void assign_range(R&& range){this->assign(range.begin(), range.end());}

            template<std::size_t Count>
            void assign(const T (&values)[Count]){this->assign(values, Count);}

            template<class U, int Rows, int Cols>
            requires(Rows == 1 || Cols == 1)
            void assign(const Eigen::Matrix<U, Rows, Cols>& values){this->assign(values.data(), values.size());}

            std::size_t size() const { return this->vector_.size(); }

            std::size_t capacity() const { 
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    return StorageTraits<Storage>::capacity;
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    return StorageTraits<Storage>::capacity;
                }else { // dynamic 
                    return this->size(); // eigen allocates exact sizes for dynamic vectors - change this once a propper dynamic capacity has been implemented
                }   
            }

            void resize(std::size_t n){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    if(this->size() < n){
                        throw std::invalid_argument("Controlpp: Cannot resize static storage");
                    }
                    // zero remaining elements
                    for(std::size_t i = n; i < this->size(); ++i){
                        this->at(i) = 0;
                    }
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    if(n > this->capacity()){
                        throw std::invalid_argument("Controlpp: Cannot resize bounded storage past its capacity");
                    }
                    this->vector_.resize(n);
                }else { // dynamic 
                    this->vector_.resize(n);
                }
            }

            T& operator[] (std::size_t n) {return this->vector_[n];}
            const T& operator[] (std::size_t n) const {return this->vector_[n];}

            inline T& at(std::size_t n) {return this->vector_[n];}
            inline const T& at(std::size_t n) const {return this->vector_[n];}

            void set_zero(){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    this->vector_.setZero();    
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    this->resize(1);
                    this->vector_.setZero();
                }else { // dynamic 
                    this->resize(1);
                    this->vector_.setZero();
                }
            }

            vector_type& vector() {return this->vector_;}
            const vector_type& vector() const {return this->vector_;}

            NewPolynomView<T> view() noexcept
            {
                return NewPolynomView<T>(data(), size());
            }

            ConstNewPolynomView<T> view() const noexcept
            {
                return ConstNewPolynomView<T>(data(), size());
            }

            T* begin() {return this->vector_.data();}
            const T* begin() const {return this->vector_.data();}
            const T* cbegin() const {return this->vector_.data();}

            T* end() {return this->begin() + this->size();}
            const T* end() const {return this->begin() + this->size();}
            const T* cend() const {return this->begin() + this->size();}

            reverse_iterator rbegin() noexcept{return reverse_iterator(end());}
            const_reverse_iterator rbegin() const noexcept{return const_reverse_iterator(end());}
            const_reverse_iterator crbegin() const noexcept{return const_reverse_iterator(cend());}

            reverse_iterator rend() noexcept{return reverse_iterator(begin());}
            const_reverse_iterator rend() const noexcept{return const_reverse_iterator(begin());}
            const_reverse_iterator crend() const noexcept{return const_reverse_iterator(cbegin());}

            T* data() {return this->vector_.data();}
            const T* data() const {return this->vector_.data();}

            std::size_t order() const {
                // search first non null element.
                std::size_t i = this->size();
                if(i <= 1){
                    return 0;
                }
                --i; // i is now pointing at the last element instead of past it

                while((i > 1) && (this->at(i) == T(0))){
                    --i;
                }
                if(this->at(i) == T(0)){
                    --i;
                }

                return i;
            }


            /**
             * @brief Sets all values with a smaller magnitude to zero and resizes to fit.
             */
            void trim(const T& value){
                for(T& elem : *this){
                    if(std::abs(elem) < std::abs(value)){
                        elem = T(0);
                    }
                }

                if constexpr (StorageTraits<Storage>::type != EStorageType::Static){
                    this->resize(this->order() + 1);
                }
            }

            void trim(){
                if constexpr (StorageTraits<Storage>::type != EStorageType::Static){
                    this->resize(this->order() + 1);
                }
            }

            template<class U>
            auto eval(const U& x) const -> decltype(T{} * x + T{}){
                using ResultType = decltype(T{} * x + T{});
                ResultType result{};
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    result = result * x + *itr;
                }
                return result;
            }

            template<class U>
            auto operator()(const U& x) const -> decltype(this->eval(x)){
                return this->eval(x);
            }

            T eval(const T& x){
                T result{};
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    result = result * x + *itr;
                }
                return result;
            }

            T operator()(const T& x) const {
                return this->eval(x);
            }

    };

    template<class T, bool IsConst>
    template<auto Storage>
    requires(!IsConst)
    BasicNewPolynomView<T, IsConst>::BasicNewPolynomView(
        NewPolynom<T, Storage>& polynomial) noexcept
        : data_(polynomial.data())
        , size_(polynomial.size())
    {
    }

    template<class T, bool IsConst>
    template<auto Storage>
    requires(IsConst)
    BasicNewPolynomView<T, IsConst>::BasicNewPolynomView(
        const NewPolynom<T, Storage>& polynomial) noexcept
        : data_(polynomial.data())
        , size_(polynomial.size())
    {
    }



    // Operator +
    // -----------------------------------------------------------------------------------------------------

    template<auto S1, auto S2>
    consteval auto polynomial_addition_storage()
    {
        constexpr EStorageType kind1 = StorageTraits<S1>::type;
        constexpr EStorageType kind2 = StorageTraits<S2>::type;
        constexpr std::size_t capacity1 = StorageTraits<S1>::capacity;
        constexpr std::size_t capacity2 = StorageTraits<S2>::capacity;
        constexpr std::size_t max_capacity = ((capacity1 > capacity2) ? capacity1 : capacity2);

        if constexpr (kind1 == EStorageType::Dynamic ||
                      kind2 == EStorageType::Dynamic)
        {
            return Dynamic;
        }
        else if constexpr (kind1 == EStorageType::Bounded ||
                           kind2 == EStorageType::Bounded)
        {
            return Bounded{max_capacity};
        }
        else
        {
            return max_capacity;
        }
    }

    template<class T1, class T2, auto S1, auto S2>
    auto operator+(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), polynomial_addition_storage<S1, S2>()>
    {
        using result_value_type = decltype(std::declval<T1>() + std::declval<T2>());
        constexpr auto result_storage = polynomial_addition_storage<S1, S2>();
        NewPolynom<result_value_type, result_storage> result;

        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if constexpr (StorageTraits<result_storage>::type != EStorageType::Static){
            result.resize(result_size);
        }

        for (std::size_t i = 0; i < result_size; ++i){
            const result_value_type lhs = (i < p1.size()) ? static_cast<result_value_type>(p1[i]) : result_value_type{};
            const result_value_type rhs = (i < p2.size()) ? static_cast<result_value_type>(p2[i]) : result_value_type{};
            result[i] = lhs + rhs;
        }
        result.trim(); // trim to check if therms have cancelled
        return result;
    }

    template<class T1, class T2, auto S2>
    auto operator+(NewPolynom<T1, Dynamic>&& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p1.resize(result_size);

        for (std::size_t i = 0; i < p2.size(); ++i){
            p1[i] += p2[i];
        }

        p1.trim(); // trim to check if therms have cancelled
        return p1;
    }

    template<class T1, class T2, auto S1>
    auto operator+(const NewPolynom<T1, S1>& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p2.resize(result_size);

        for (std::size_t i = 0; i < p1.size(); ++i){
            p2[i] = p1[i] + p2[i];
        }
        
        p2.trim(); // trim to check if therms have cancelled
        return p2;
    }

    template<class T1, class T2>
    auto operator+(NewPolynom<T1, Dynamic>&& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if(p1.size() > p2.size()){
            p1.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p1[i] = p1[i] + p2[i];
            }
            p1.trim(); // trim to check if therms have cancelled
            return p1;
        }else{
            p2.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p2[i] = p1[i] + p2[i];
            }
            p2.trim(); // trim to check if therms have cancelled
            return p2;
        }
    }

    // operator -
    // ---------------------------------------------------------------------------------------------------------------------

    template<class T1, class T2, auto S1, auto S2>
    auto operator-(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), polynomial_addition_storage<S1, S2>()>
    {
        using result_value_type = decltype(std::declval<T1>() - std::declval<T2>());
        constexpr auto result_storage = polynomial_addition_storage<S1, S2>();
        NewPolynom<result_value_type, result_storage> result;

        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if constexpr (StorageTraits<result_storage>::type != EStorageType::Static){
            result.resize(result_size);
        }

        for (std::size_t i = 0; i < result_size; ++i){
            const result_value_type lhs = (i < p1.size()) ? static_cast<result_value_type>(p1[i]) : result_value_type{};
            const result_value_type rhs = (i < p2.size()) ? static_cast<result_value_type>(p2[i]) : result_value_type{};
            result[i] = lhs - rhs;
        }
        result.trim(); // trim to check if therms have cancelled
        return result;
    }

    template<class T1, class T2, auto S2>
    auto operator-(NewPolynom<T1, Dynamic>&& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p1.resize(result_size);

        for (std::size_t i = 0; i < p2.size(); ++i){
            p1[i] -= p2[i];
        }

        p1.trim(); // trim to check if therms have cancelled
        return p1;
    }

    template<class T1, class T2, auto S1>
    auto operator-(const NewPolynom<T1, S1>& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p2.resize(result_size);

        for (std::size_t i = 0; i < p1.size(); ++i){
            p2[i] = p1[i] - p2[i];
        }
        
        p2.trim(); // trim to check if therms have cancelled
        return p2;
    }

    template<class T1, class T2>
    auto operator-(NewPolynom<T1, Dynamic>&& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if(p1.size() > p2.size()){
            p1.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p1[i] = p1[i] - p2[i];
            }
            p1.trim(); // trim to check if therms have cancelled
            return p1;
        }else{
            p2.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p2[i] = p1[i] - p2[i];
            }
            p2.trim(); // trim to check if therms have cancelled
            return p2;
        }
    }

    // Formating
    // ---------------------------------------------------------------------------------------
    template<class T>
    void print(std::ostream& stream, const ConstNewPolynomView<T>& p, std::string_view var = "x"){
        bool first = true;
        for(std::size_t i = 0; i < p.size(); ++i){
            if(p[i] == 0){
                continue;
            }
            
            if(p[i] < 0){
                if(first == true){
                    stream << "-";
                }else{
                    stream << " - ";
                }
            }else if (first == false){
                stream << " + ";
            }

            stream << std::abs(p[i]);
            
            if(i >= 1){
                stream << var;
            }

            if(i >= 2){
                stream << "^" << i;
            }

            first = false;
        }
    }

    template<class T>
    std::ostream& operator<< (std::ostream& stream, const ConstNewPolynomView<T>& p){
        print(stream, p);
        return stream;
    }


    template<class T, auto Storage>
    void print(std::ostream& stream, const NewPolynom<T, Storage>& p, std::string_view var = "x"){
        print(stream, p.view(), var);
    }

    template<class T, auto Storage>
    std::ostream& operator<<(std::ostream& stream, const NewPolynom<T, Storage>& p){
        print(stream, p.view());
        return stream;
    }


    // parsing
    // --------------------------------------------------------------------------------------------------------

    /**
     * Returns the highest order found in the parsed prefix, or zero when no
     * polynomial term can be parsed. An empty variable also returns zero.
     */
    std::size_t polynom_order(std::string_view str, std::string_view var="x");


    bool is_space(char character) noexcept;

    void skip_polynomial_spaces(std::string_view str, std::size_t& pos) noexcept;

    bool parse_polynomial_number(
            std::string_view str,
            std::size_t pos,
            long double& value,
            std::size_t& end) noexcept;

    struct PolynomialTerm
    {
        long double coefficient = 0.0L;
        std::size_t power = 0;
        std::size_t end = 0;
    };

    bool parse_polynomial_term(
            std::string_view str,
            std::string_view var,
            std::size_t pos,
            bool first_term,
            PolynomialTerm& term);


    /**
     * Parses a polynomial prefix into p and returns the number of consumed
     * characters. Returns zero for invalid input, an empty variable, or when
     * the output storage cannot hold the parsed order. On a zero return p is
     * left unchanged. Trailing text that does not begin another signed term
     * ends the successfully parsed prefix.
     *
     * Storage allocation failures may still propagate from the polynomial's
     * resize operation.
     */
    template<class T, auto Storage>
    std::size_t parse(std::string_view str, NewPolynom<T, Storage>& p, std::string_view var="x"){
        if(var.empty())
        {
            return 0;
        }

        std::size_t order = 0;
        std::size_t consumed = 0;
        std::size_t pos = 0;
        bool first_term = true;
        clearPolynomialTerm term;
        while(parse_polynomial_term(str, var, pos, first_term, term))
        {
            if(term.power == std::numeric_limits<std::size_t>::max())
            {
                return 0;
            }
            if(term.power > order)
            {
                order = term.power;
            }
            consumed = term.end;
            pos = term.end;
            first_term = false;
        }

        if(first_term)
        {
            return 0;
        }

        const std::size_t required_size = order + 1;
        if constexpr(StorageTraits<Storage>::type != EStorageType::Dynamic){
            if(required_size > StorageTraits<Storage>::capacity){
                return 0;
            }
        }

        p.resize(required_size);
        for(std::size_t i = 0; i < p.size(); ++i){
            p[i] = T{};
        }

        pos = 0;
        first_term = true;
        while(parse_polynomial_term(str, var, pos, first_term, term))
        {
            p[term.power] += static_cast<T>(term.coefficient);
            pos = term.end;
            first_term = false;
        }

        return consumed;
    }

} // namespace name

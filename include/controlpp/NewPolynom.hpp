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

    template<class>
    struct is_new_polynom : std::false_type{};

    template<class T, auto Storage>
    struct is_new_polynom<NewPolynom<T, Storage>> : std::true_type{};

    template<class T>
    inline constexpr bool is_new_polynom_v =
        is_new_polynom<std::remove_cvref_t<T>>::value;

    // Non-owning views are invalidated when the polynomial reallocates or is destroyed.
    template<class T, bool IsConst>
    class BasicNewPolynomView{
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
            for (size_type i = size_; i > 0; --i){
                result = result * x + data_[i - 1];
            }
            return result;
        }

        template<class U>
        auto operator() (const U& x) const -> decltype(T{} * x + T{})
        {
            return this->eval(x);
        }

        void eval(T* out, std::size_t out_size, const T* in, std::size_t in_size){
            Eigen::Map<Eigen::Array<T, Eigen::Dynamic, 1>> out_map(out, static_cast<Eigen::Index>(out_size));
            Eigen::Map<const Eigen::Array<T, Eigen::Dynamic, 1>> in_map(in, static_cast<Eigen::Index>(in_size));
            for(std::size_t i = this->size_; i > 0; --i){
                out_map = out_map * in_map + data_[i - 1];
            }
        }

    };

    template<class T>
    using NewPolynomView = BasicNewPolynomView<T, false>;

    template<class T>
    using ConstNewPolynomView = BasicNewPolynomView<T, true>;

    // Forward declaration
    template<class T, auto Storage>
    std::size_t parse(NewPolynom<T, Storage>& out, std::string_view str, std::size_t ipos = 0, std::string_view varname = "x");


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
                this->vector_.set_zero();
            };

            NewPolynom(const NewPolynom&) = default;
            NewPolynom(NewPolynom&&) = default;
            NewPolynom& operator=(const NewPolynom&) = default;
            NewPolynom& operator=(NewPolynom&&) = default;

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

            /**
             * @todo change: return an `std::optional` or `std::expected`
             */
            static NewPolynom from(std::string_view str, std::size_t pos = 0, std::string_view var = "x"){
                NewPolynom poly;
                (void)parse(poly, str, pos, var);
                return poly;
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
            void assign(R&& range){this->assign(range.begin(), range.end());}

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

            /**
             * @brief resizes the polynomial
             * 
             * For Dynamic Polynoms
             * --------------------
             * 
             * - If the new size is larger than the existing size may allocate storate.
             * - If the new size is smaller, resuses existing storage buffers. 
             *   Use `shrink_to_fit()` to use a smaller buffer instead.
             * - May invalidate iterators on growing sizes.
             */
            void resize(std::size_t n){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    if(n > this->capacity()){
                        throw std::length_error("Cannot resize stataic polynom past its size");
                    }
                    for(std::size_t i = n; i < this->capacity(); ++i){
                        this->at(i) = T{};
                    }
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    if(n > this->capacity()){
                        throw std::length_error("Cannot resize bounded polynom past its capacity");
                    }
                    this->vector_.resize(n);
                }else { // dynamic 
                    return this->vector_.resize(n);
                }  
            }

            void clear(){
                this->resize(0);
            }

            void reserve(std::size_t n){
                return this->vector_.reserve(n);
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

            /**
             * @todo Make `vector()` return the eigen vector or a map of it and not the controlpp::Vector which is just a storage container
             */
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

            void eval(T* out, std::size_t out_size, const T* in, std::size_t in_size){
                Eigen::Map<Eigen::Array<T, Eigen::Dynamic, 1>> y(out, static_cast<Eigen::Index>(out_size));
                Eigen::Map<const Eigen::Array<T, Eigen::Dynamic, 1>> x(in, static_cast<Eigen::Index>(in_size));
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    y *= x;
                    y += *itr;
                }
            }

            template<class U>
            void eval(U* out, std::size_t out_size, const U* in, std::size_t in_size) const
            {
                Eigen::Map<Eigen::Array<U, Eigen::Dynamic, 1>> y(out, static_cast<Eigen::Index>(out_size));
                Eigen::Map<const Eigen::Array<U, Eigen::Dynamic, 1>> x(in, static_cast<Eigen::Index>(in_size));
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    y *= x;
                    y += *itr;
                }
            }
    };

    /**
     * @brief Namespace for Predefined polynomials
     */
    namespace polynom{
        /**
         * @brief The x variable as a polynomial
         * @details uses double
         */
        const NewPolynom<double, 2> x{0.0, 1.0};

        /**
         * @brief The x variable as a polynomial
         * @details uses float
         */
        const NewPolynom<float, 2> xf{0.0f, 1.0f};
    }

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

    // Operator ==
    // -----------------------------------------------------------------------------------------------------
    template<class T1, class T2, auto S1, auto S2>
    bool operator==(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
    {
        const std::size_t p1_order = p1.order();
        const std::size_t p2_order = p2.order();
        
        if(p1_order != p2_order){
            return false;
        }

        const auto result = p1.vector().vector().head(p1_order) == p2.vector().vector().head(p1_order);
        return result;
    }

    template<class T1, class T2, auto S1, auto S2>
    bool operator!=(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
    {
        return !(p1 == p2);
    }


    // Operator +
    // -----------------------------------------------------------------------------------------------------

    template<auto S1, auto S2>
    consteval auto polynomial_addition_storage(){
        constexpr EStorageType kind1 = StorageTraits<S1>::type;
        constexpr EStorageType kind2 = StorageTraits<S2>::type;
        constexpr std::size_t capacity1 = StorageTraits<S1>::capacity;
        constexpr std::size_t capacity2 = StorageTraits<S2>::capacity;
        constexpr std::size_t result_capacity = ((capacity1 > capacity2) ? capacity1 : capacity2);

        if constexpr (kind1 == EStorageType::Dynamic || kind2 == EStorageType::Dynamic){
            return Dynamic;
        }else if constexpr (kind1 == EStorageType::Bounded || kind2 == EStorageType::Bounded){
            return Bounded{result_capacity};
        }else{
            return result_capacity;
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
    
    /**
     * @brief Polynomial addition with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    auto operator+(const NewPolynom<T1, S1>& p1, const T2& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), S1>
    {
        using result_value_type = decltype(std::declval<T1>() + std::declval<T2>());
        NewPolynom<result_value_type, S1> result = p1;
        if(result.size() == 0){
            result.resize(1);
        }
        result[0] += p2;
        result.trim(); 
        return result;
    }

    /**
     * @brief Polynomial addition with scalar
     * 
     * Optimised for rvalue polynomials, modifies the polynomial in place.
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    auto operator+(NewPolynom<T1, S1>&& p1, const T2& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), S1>
    {
        if(p1.size() == 0){
            p1.resize(1);
        }
        p1[0] += p2;
        p1.trim(); 
        return std::move(p1);
    }

    /**
     * @brief polynomial addition with lhs scalar and rhs polynomial
     */
    template<class T1, class T2, auto S2>
    requires (!is_new_polynom_v<T1>)
    auto operator+(const T1& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), S2>
    {
        using result_value_type = decltype(std::declval<T1>() + std::declval<T2>());
        NewPolynom<result_value_type, S2> result = p2;
        if(result.size() == 0){
            result.resize(1);
        }
        result[0] += p1;
        result.trim(); 
        return result;
    }

    /**
     * @brief polynomial addition with lhs scalar and rhs polynomial
     * 
     * Optimised for rvalue polynomials, modifies the polynomial in place.
     */
    template<class T1, class T2, auto S2>
    requires (!is_new_polynom_v<T1>)
    auto operator+(const T1& p1, NewPolynom<T2, S2>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), S2>
    {
        if(p2.size() == 0){
            p2.resize(1);
        }
        p2[0] += p1;
        p2.trim(); 
        return std::move(p2);
    }

    /**
     * @brief polynomial in place addition
     */
    template<class T1, class T2, auto S1, auto S2>
    NewPolynom<T1, S1>& operator+=(NewPolynom<T1, S1>& self, const NewPolynom<T2, S2>& other)
    {
        const std::size_t result_size = (self.size() > other.size()) ? self.size() : other.size();
        self.resize(result_size);

        for (std::size_t i = 0; (i < other.size()) && (i < self.size()); ++i){
            self[i] += other[i];
        }

        self.trim(); // trim to check if therms have cancelled
        return self;
    }
    
    /**
     * @brief polynomial in place addition with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    NewPolynom<T1, S1>& operator+=(NewPolynom<T1, S1>& self, const T2& scalar)
    {
        if(self.size() == 0){
            self.resize(1);
        }
        self[0] += scalar;
        self.trim(); // trim to check if therms have cancelled
        return self;
    }

    // operator -
    // ---------------------------------------------------------------------------------------------------------------------

    /**
     * @brief Polynomial subtraction with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    auto operator-(const NewPolynom<T1, S1>& p1, const T2& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), S1>
    {
        using result_value_type = decltype(std::declval<T1>() - std::declval<T2>());
        NewPolynom<result_value_type, S1> result = p1;
        if(result.size() == 0){
            result.resize(1);
        }
        result[0] = result[0] - p2;
        result.trim();
        return result;
    }

    /**
     * @brief Polynomial subtraction with scalar
     *
     * Optimised for rvalue polynomials, modifies the polynomial in place.
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
        && std::same_as<decltype(std::declval<T1>() - std::declval<T2>()), T1>
        && requires(T1& coefficient, const T2& scalar){ coefficient -= scalar; }
    auto operator-(NewPolynom<T1, S1>&& p1, const T2& p2)
        -> NewPolynom<T1, S1>
    {
        if(p1.size() == 0){
            p1.resize(1);
        }
        p1[0] -= p2;
        p1.trim();
        return std::move(p1);
    }

    /**
     * @brief Subtraction of a polynomial from a scalar
     */
    template<class T1, class T2, auto S2>
    requires (!is_new_polynom_v<T1>)
    auto operator-(const T1& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), S2>
    {
        using result_value_type = decltype(std::declval<T1>() - std::declval<T2>());
        NewPolynom<result_value_type, S2> result = p2;
        if(result.size() == 0){
            result.resize(1);
            result[0] = p1;
        }else{
            result[0] = p1 - p2[0];
            for(std::size_t i = 1; i < result.size(); ++i){
                result[i] = -static_cast<result_value_type>(p2[i]);
            }
        }
        result.trim();
        return result;
    }

    /**
     * @brief Subtraction of an rvalue polynomial from a scalar
     *
     * Optimised for rvalue polynomials, modifies the polynomial in place.
     */
    template<class T1, class T2, auto S2>
    requires (!is_new_polynom_v<T1>)
        && std::same_as<decltype(std::declval<T1>() - std::declval<T2>()), T2>
        && std::convertible_to<T1, T2>
        && requires(T1& scalar, T2& coefficient){
            { scalar - coefficient } -> std::convertible_to<T2>;
            { -coefficient } -> std::convertible_to<T2>;
        }
    auto operator-(const T1& p1, NewPolynom<T2, S2>&& p2)
        -> NewPolynom<T2, S2>
    {
        if(p2.size() == 0){
            p2.resize(1);
            p2[0] = p1;
        }else{
            p2[0] = p1 - p2[0];
            for(std::size_t i = 1; i < p2.size(); ++i){
                p2[i] = -p2[i];
            }
        }
        p2.trim();
        return std::move(p2);
    }

    /**
     * @brief Polynomial subtraction
     */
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

    /**
     * @brief Polynom subtraction specialised for lhs lvalues
     */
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

    /**
     * @brief Polynomial subtractions 
     */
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

    /**
     * @brief polynomial in place subtraction
     */
    template<class T1, class T2, auto S1, auto S2>
    NewPolynom<T1, S1>& operator-=(NewPolynom<T1, S1>& self, const NewPolynom<T2, S2>& other)
    {
        const std::size_t result_size = (self.size() > other.size()) ? self.size() : other.size();
        self.resize(result_size);

        for (std::size_t i = 0; (i < other.size()) && (i < self.size()); ++i){
            self[i] -= other[i];
        }

        self.trim(); // trim to check if therms have cancelled
        return self;
    }
    
    /**
     * @brief polynomial in place subtraction with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    NewPolynom<T1, S1>& operator-=(NewPolynom<T1, S1>& self, const T2& scalar)
    {
        if(self.size() == 0){
            self.resize(1);
        }
        self[0] -= scalar;
        self.trim(); // trim to check if therms have cancelled
        return self;
    }

    // operator *
    // ---------------------------------------------------------------------------------------------------------------------

    template<auto S1, auto S2>
    consteval auto polynomial_multiplication_storage(){
        constexpr EStorageType kind1 = StorageTraits<S1>::type;
        constexpr EStorageType kind2 = StorageTraits<S2>::type;
        constexpr std::size_t capacity1 = StorageTraits<S1>::capacity;
        constexpr std::size_t capacity2 = StorageTraits<S2>::capacity;

        if constexpr (kind1 == EStorageType::Dynamic || kind2 == EStorageType::Dynamic){
            return Dynamic;
        }else if constexpr (kind1 == EStorageType::Bounded || kind2 == EStorageType::Bounded){
            return Bounded{std::max(capacity1, capacity2)};
        }else{
            return capacity1 + capacity2 - 1;
        }
    }

    /**
     * @brief Polynomial multiplication
     * 
     * 
     */
    template<class T1, class T2, auto S1, auto S2>
    auto operator*(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() * std::declval<T2>()), polynomial_multiplication_storage<S1, S2>()>
    {
        using result_value_type = decltype(std::declval<T1>() * std::declval<T2>());
        constexpr auto result_storage = polynomial_multiplication_storage<S1, S2>();
        NewPolynom<result_value_type, result_storage> result;
        result.set_zero();

        const std::size_t result_size = p1.size() + p2.size() - 1;
        if constexpr (StorageTraits<result_storage>::type != EStorageType::Static){
            result.resize(result_size);
        }

        if constexpr (StorageTraits<result_storage>::type == EStorageType::Static){
            if constexpr (StorageTraits<S1>::capacity < StorageTraits<S2>::capacity){
                for(std::size_t i = 0; i < p2.size(); ++i){
                    result.vector().vector().segment(i, p1.size()) += p1.vector().vector() * p2[i];
                }
            }else{
                for(std::size_t i = 0; i < p1.size(); ++i){
                    result.vector().vector().segment(i, p2.size()) += p2.vector().vector() * p1[i];
                }
            }
        }else{
            if(p1.size() > p2.size()){
                for(std::size_t i = 0; i < p2.size(); ++i){
                    result.vector().vector().segment(i, p1.size()) += p1.vector().vector() * p2[i];
                }
            }else{
                for(std::size_t i = 0; i < p1.size(); ++i){
                    result.vector().vector().segment(i, p2.size()) += p2.vector().vector() * p1[i];
                }
            }
        }

        result.trim(); // trim to check if therms have cancelled
        return result;
    }

    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    auto operator*(const NewPolynom<T1, S1>& p1, const T2& p2)
        -> NewPolynom<decltype(std::declval<T1>() * std::declval<T2>()), S1>
    {
        const NewPolynom<T1, S1> result = p1.vector().vector() * p2;
        return result;
    }

    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
        && std::same_as<decltype(std::declval<T1>() * std::declval<T2>()), T1>
        && requires(T1& coefficient, const T2& scalar){ coefficient *= scalar; }
    auto operator*(NewPolynom<T1, S1>&& p1, const T2& p2)
        -> NewPolynom<T1, S1>
    {
        p1.vector().vector() *= p2;
        return std::move(p1);
    }

    template<class T1, class T2, auto S2>
    requires (!is_new_polynom_v<T2>)
    auto operator*(const T2& p1, const NewPolynom<T1, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() * std::declval<T2>()), S2>
    {
        const NewPolynom<T1, S2> result = p2.vector().vector() * p1;
        return result;
    }

    template<class T1, class T2, auto S2>
    requires (!is_new_polynom_v<T1>)
        && std::same_as<decltype(std::declval<T1>() * std::declval<T2>()), T2>
        && requires(T2& coefficient, const T1& scalar){ coefficient *= scalar; }
    auto operator*(const T1& p1, NewPolynom<T2, S2>&& p2)
        -> NewPolynom<T2, S2>
    {
        p2.vector().vector() *= p1;
        return std::move(p2);
    }

    /**
     * @brief Polynomial in place multiplication
     */
    template<class T1, class T2, auto S1, auto S2>
    NewPolynom<T1, S1>& operator*=(NewPolynom<T1, S1>& self, const NewPolynom<T2, S2>& other)
    {
        self = self * other;
        return self;
    }

    /**
     * @brief Polynomial in place multiplication with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    NewPolynom<T1, S1>& operator*=(NewPolynom<T1, S1>& self, const T2& scalar)
    {
        self.vector().vector() *= scalar;
        return self;
    }

    // operator /
    // ---------------------------------------------------------------------------------------------------------------------

    template<class T, auto DivStorage, auto ModStorage>
    struct PolynomDivModResult{
        NewPolynom<T, DivStorage> div;
        NewPolynom<T, ModStorage> mod;
    };

    template<auto S1, auto S2>
    consteval auto polynomial_div_storage(){
        constexpr EStorageType kind1 = StorageTraits<S1>::type;
        constexpr EStorageType kind2 = StorageTraits<S2>::type;
        constexpr std::size_t capacity1 = StorageTraits<S1>::capacity;
        constexpr std::size_t capacity2 = StorageTraits<S2>::capacity;

        /*
        (1 + x + x^2 + x^3) : (1 + x) = x^2 + ...
        */
        //constexpr std::size_t result_capacity = ((capacity1 + 1) > capacity2) ? ((capacity1 + 1) - capacity2) : 0;

        // but a static polynom could also divide by one that is smaller than its size.
        // so worst case the result polynom has the same size than the lhs operand.

        
        if constexpr (kind1 == EStorageType::Dynamic || kind2 == EStorageType::Dynamic){
            return Dynamic;
        }else if constexpr (kind1 == EStorageType::Bounded || kind2 == EStorageType::Bounded){
            return Bounded{std::max(capacity1, capacity2)};
        }else{
            return capacity1;
        }
    }

    template<auto S1, auto S2>
    consteval auto polynomial_mod_storage(){
        constexpr EStorageType kind1 = StorageTraits<S1>::type;
        constexpr EStorageType kind2 = StorageTraits<S2>::type;
        constexpr std::size_t capacity1 = StorageTraits<S1>::capacity;
        constexpr std::size_t capacity2 = StorageTraits<S2>::capacity;

        if constexpr (kind1 == EStorageType::Dynamic || kind2 == EStorageType::Dynamic){
            return Dynamic;
        }else if constexpr (kind1 == EStorageType::Bounded || kind2 == EStorageType::Bounded){
            return Bounded{std::max(capacity1, capacity2)};
        }else{
            return (capacity2 > 1) ? capacity2 - 1 : 1;
        }
    }

    /**
     * @brief Polynomial division with remainder
     * 
     * Calculates the quotient and remainder of two polynomials.
     * 
     * Harden division and modulo. 
     * Handle stray zero coefficients and near zero coefficients. 
     * Handle division by zero polynomial.
     * Make numerically more stable by using a threshold for zero coefficients relative to their previous value before subtraction. 
     */
    template<class T1, class T2, auto S1, auto S2>
    auto div_mod(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> PolynomDivModResult<
                decltype(std::declval<T1>() / std::declval<T2>()), 
                polynomial_div_storage<S1, S2>(),
                polynomial_mod_storage<S1, S2>()>
    {
        using result_value_type = decltype(std::declval<T1>() / std::declval<T2>());
        
        const std::size_t div_size = ((p1.size() + 1) > p2.size()) 
                                        ? ((p1.size() + 1) - p2.size()) 
                                        : 0;

        NewPolynom<result_value_type, polynomial_div_storage<S1, S2>()> quotient;
        quotient.resize(div_size);
        NewPolynom<result_value_type, S1> remainder = p1;

        for(std::size_t i; i < div_size; ++i){
            // calculate the division result for this iteration
            quotient[div_size - 1 - i] = remainder[p1.size() - 1 - i] / p2[p2.size() - 1];

            // calculate the remainder for this iteration
            remainder -= quotient[div_size - 1 - i] * p2;
            remainder[p1.size() - 1 - i] = 0; // set the last element to exact zero, as it is now part of the quotient
            remainder.trim(); // trim to check if therms have cancelled
        }

        PolynomDivModResult<result_value_type, polynomial_div_storage<S1, S2>(), polynomial_mod_storage<S1, S2>()> result;
        result.div = std::move(quotient);
        result.mod = std::move(remainder);
        return result;
    }

    template<class T1, class T2, auto S1, auto S2>
    inline auto operator/(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() / std::declval<T2>()), polynomial_div_storage<S1, S2>()>
    {
        const auto result = div_mod(p1, p2);
        return std::move(result.div);
    }

    /**
     * @brief Polynomial division with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    auto operator/ (const NewPolynom<T1, S1>& p1, const T2& p2)
        -> NewPolynom<decltype(std::declval<T1>() / std::declval<T2>()), S1>
    {
        using result_value_type = decltype(std::declval<T1>() / std::declval<T2>());
        NewPolynom<result_value_type, S1> result = p1;
        result.vector().vector() /= p2;
        return result;
    }

    /**
     * @brief Polynomial division with scalar
     * 
     * Optimised for rvalue polynomials, modifies the polynomial in place.
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    auto operator/ (NewPolynom<T1, S1>&& p1, const T2& p2)
        -> NewPolynom<decltype(std::declval<T1>() / std::declval<T2>()), S1>
    {
        p1.vector().vector() /= p2;
        return std::move(p1);
    }

    /**
     * @brief Polynomial in place division with scalar
     */
    template<class T1, class T2, auto S1>
    requires (!is_new_polynom_v<T2>)
    NewPolynom<T1, S1>& operator/=(NewPolynom<T1, S1>& self, const T2& scalar)
    {
        self.vector().vector() /= scalar;
        return self;
    }
    
    /**
     * @brief Polynomial in place division
     */
    template<class T1, class T2, auto S1, auto S2>
    NewPolynom<T1, S1>& operator/=(NewPolynom<T1, S1>& self, const NewPolynom<T2, S2>& other)
    {
        self = self / other;
        return self;
    }


    template<class T1, class T2, auto S1, auto S2>
    inline auto operator%(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() / std::declval<T2>()), polynomial_mod_storage<S1, S2>()>
    {
        const auto result = div_mod(p1, p2);
        return std::move(result.mod);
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
    // --------------------------------------------------------------------------

    template<class T = double>
    struct PolynomTerm{
        T param;
        std::size_t exponent;
    };

    template<std::integral T>
    requires (!std::same_as<T, bool>)
    std::size_t parse(T& out, std::string_view str, std::size_t pos){
        if (pos >= str.size()){
            return str.npos;
        }

        T value{};
        const char* first = str.data() + pos;
        const char* last = str.data() + str.size();

        const auto result = std::from_chars(first, last, value, 10);
        if (result.ec != std::errc{} || result.ptr == first){
            return str.npos;
        }

        out = value;
        return static_cast<std::size_t>(result.ptr - str.data());
    }

    template<std::floating_point T>
    std::size_t parse(T& out, std::string_view str, std::size_t pos){
        if (pos >= str.size()){
            return str.npos;
        }

        T value{};
        const char* first = str.data() + pos;
        const char* last = str.data() + str.size();

        const auto result = std::from_chars(first, last, value, std::chars_format::general);
        if (result.ec != std::errc{} || result.ptr == first){
            return str.npos;
        }

        out = value;
        return static_cast<std::size_t>(result.ptr - str.data());
    }

    /**
     * @brief Parses a single polynomial term
     * 
     * Parses a single polynomial term like: 
     * 3, 3x, 3*x, 3x^2, 3*x^2, ...
     * 
     * 
     * @param out The out parameter, the polynom will be stored here
     * @param str The input string to parse from
     * @param pos The position at which to start parsing in the input string
     * @param var The name of the variable being used
     * 
     * @returns The position after the characters that have been parsed into the `out` term or `str.npos` if no term could be parsed or an error occurred.
     */
    template<class T>
    std::size_t parse_polynom_term(PolynomTerm<T>& out, std::string_view str, std::size_t pos = 0, std::string_view var = "x"){
        out.param = T(0);
        out.exponent = T(0);
        std::size_t ipos = pos;

        // skip spaces
        ipos = str.find_first_not_of(" \t", ipos);
        if(ipos == str.npos){
            return str.npos;
        }

        bool positive = true;
        // parse optional sign
        if(str[ipos] == '-'){
            positive = false;
            ++ipos;
            if(ipos > str.size()){
                return str.npos;
            }
        }else if(str[ipos] == '+'){
            ++ipos;
        }

        // skip spaces
        ipos = str.find_first_not_of(" \t", ipos);
        if(ipos == str.npos){
            return str.npos;
        }

        // try parsing the parameter
        bool has_param = false;
        T param{};
        const std::size_t pos_n = parse<T>(param, str, ipos);
        if(pos_n == str.npos){
            has_param = false;
            out.param = positive ? 1 : (-1);
        }else{
            has_param = true;
            out.param = positive ? param : (-param);
            ipos = pos_n;

            // skip optional whitespaces and multiplication *
            {
                const std::size_t pos_n = str.find_first_not_of(" \t", ipos);
                if(pos_n == str.npos){
                    // valid parse if there is nothing left
                    return ipos; 
                }   
                ipos = pos_n;
            }

            if(str[ipos] == '*'){
                ++ipos;
                if(ipos > str.size()){
                    --ipos;
                    return ipos;
                }
            }
        }

        // skip optional whitespaces
        ipos = str.find_first_not_of(" \t", ipos);
        if(ipos == str.npos){
            return str.npos;
        }

        // next should be the variable
        if(str.substr(ipos, var.size()) != var){
            out.exponent = 0;
            if(has_param == true){
                return ipos;
            }else{
                return str.npos;
            }
            return ipos;
        }

        // there is at least an order 1 exponent
        out.exponent = 1;
        ipos += var.size(); 

        // skip optional whitespaces
        {
            const size_t pos_n = str.find_first_not_of(" \t", ipos);
            if(pos_n == str.npos){
                return ipos;
            }
            ipos = pos_n;
        }

        // next should be the exponent '^' 
        if(str[ipos] != '^'){
            return ipos;
        }
        ++ipos;
        if(ipos > str.size()){
            return str.npos;
        }

        // skip optional whitespaces
        ipos = str.find_first_not_of(" \t", ipos);
        if(ipos == str.npos){
            return str.npos;
        }

        // next should be the exponent number
        std::size_t exponent = str.npos;
        const std::size_t result = parse<std::size_t>(exponent, str, ipos);
        if(result == str.npos){
            return str.npos;
        }else{
            out.exponent = exponent;
            return result;
        }
    }

    /**
     * @brief Parses a string into a polynomial
     */
    template<class T, auto Storage>
    std::size_t parse(NewPolynom<T, Storage>& out, std::string_view str, std::size_t ipos, std::string_view varname){
        // clear for a clean rewrite
        out.clear();

        // find largest exponent
        std::size_t max_exponent = 0;
        {
            PolynomTerm<T> term;
            std::size_t pos = ipos;
            while((pos < str.size()) && (pos != str.npos)){
                pos = parse_polynom_term(term, str, pos, varname);
                if(pos != str.npos){
                    max_exponent = std::max(max_exponent, term.exponent);
                }
            }
        }

        // resize polynomial to largest exponent
        out.resize(max_exponent + 1);

        // parse and accumulate
        
        PolynomTerm<T> term;
        std::size_t result = ipos;
        std::size_t pos = ipos;
        while((pos < str.size()) && (pos != str.npos)){
            pos = parse_polynom_term(term, str, pos, varname);
            if(pos != str.npos){
                out[term.exponent] += term.param;
                result = pos;
            }
        }
    
        return result;
    }

} // namespace name

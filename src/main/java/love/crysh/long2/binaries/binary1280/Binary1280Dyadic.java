package love.crysh.long2.binaries.binary1280;

/**
 * 由整数幅值与位权构造 {@link Binary1280}：对库内 {@code Binary1280Rounding} 与 {@code Binary1280Encoding} 的公开转发。
 *
 * <p>
 * 库没有公开「整数幅值加位权」这个入口，而精确链要在定宽整数累加之后一次性舍入，需要的正是它。
 * {@code roundDyadic} 是包私有，所以转发件放在这个包里。舍入仍由库自己的最近取偶实现给出，本类不重写任何判据。
 *
 * <p>
 * 幅值取库自己的 {@code magnitude}，低位在前、正规数已补隐含位，因此与 {@code roundDyadic} 的分组顺序是同一套，
 * 不另立约定。两者一并转发，是为了将来的调用点只有一处顺序定义。
 *
 * <p>
 * 分组长度不限：{@code roundDyadic} 按 {@code WORDS} 保留有效窗口，窗口以下的位参与中点与粘滞判定，所以三十七组
 * 的分组可以直接传入。指数越上溢界给无穷，低于 {@code QMIN - 1} 给零，{@code quantum} 钳到 {@code QMIN}，
 * 次正规数走同一条最近取偶。零结果由 {@code negative} 给出正零或负零。
 *
 * <p>
 * 不转发四参重载：那个方向的舍入只服务除法的中点，乘法与本次重建都走三参，多一个入口只多一种选错的可能。
 */
public final class Binary1280Dyadic {

    private Binary1280Dyadic() {
    }

    /** 该值的精确幅值，低位在前，正规数已补隐含位。非有限值由库自己抛。 */
    public static long[] magnitude(Binary1280 value) {
        return Binary1280Encoding.magnitude(value);
    }

    /**
     * 把 {@code magnitude * 2^scale} 按最近取偶舍入成 {@link Binary1280}。
     *
     * @param negative  结果的符号，零值据此给正零或负零
     * @param magnitude 低位在前的非负整数分组
     * @param scale     {@code magnitude} 最低位的二进制位权
     */
    public static Binary1280 roundDyadic(boolean negative, long[] magnitude, long scale) {
        return Binary1280Rounding.roundDyadic(negative, magnitude, scale);
    }
}

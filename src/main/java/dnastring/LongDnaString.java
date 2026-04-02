package dnastring;

/**
 * Represents a DNA sequence using longs for efficient storage and operations
 */
public class LongDnaString{
	// Mapping from nucleotide values to characters
	private final static char[] INT_TO_CHAR = new char[]{'A', 'C', 'T', 'G'};
	private final static long[] INT_TO_COMPLEMENT_INT = new long[]{2, 3, 0, 1};
	// Bit mask for the first bit of each base.
	private final static long FIRST_BIT_OF_BASES = 0x5555555555555555L;
	// Bit mask for the second bit of each base.
	private final static long SECOND_BIT_OF_BASES = 0xaaaaaaaaaaaaaaaaL;
	// Number of bases per unit
	private final static int BASES_PER_ARRAY_ELEMENT = 32;
	// bitmask to transfer byte to two bits
	private final static long NUCLEOTIDE_BIT_MASK = 6L;
	// Total number of bits used for storage
	private final static int LAST_BIT = 64;
	private final long POS_INT_BITMASK = Integer.MAX_VALUE;
	// Array storing the long values of the DNA sequence
	private final long[] value;

	// Length of the DNA sequence
	private final int length;

	/**
	 * Constructs a LongDnaString from the given string representation of DNA sequence.
	 *
	 * @param s The string representation of the DNA sequence.
	 */
	public LongDnaString(String s) {
		this.length = s.length();
		// prepare long array
		int encodingSize = Math.ceilDiv(this.length, BASES_PER_ARRAY_ELEMENT);
		this.value = new long[encodingSize];

		int intIndex = 0;
		int encodingArrayIndex = 0;
		for (char aa : s.toCharArray()) {
			this.value[encodingArrayIndex] |= ((NUCLEOTIDE_BIT_MASK & aa) >>> 1) << (intIndex * 2);

			intIndex++;
			if (intIndex == BASES_PER_ARRAY_ELEMENT) {
				intIndex = 0;
				encodingArrayIndex++;
			}
		}
	}

	public LongDnaString(byte[] value) {
		this.length = value.length;
		// prepare long array
		int encodingSize = Math.ceilDiv(this.length, BASES_PER_ARRAY_ELEMENT);
		this.value = new long[encodingSize];

		int intIndex = 0;
		int encodingArrayIndex = 0;
		for (byte aa : value) {
			this.value[encodingArrayIndex] |= ((NUCLEOTIDE_BIT_MASK & aa) >>> 1) << (intIndex * 2);

			intIndex++;
			if (intIndex == BASES_PER_ARRAY_ELEMENT) {
				intIndex = 0;
				encodingArrayIndex++;
			}
		}
	}

	/**
	 * Constructs a LongDnaString from the given array of long integers and length.
	 *
	 * @param value  The array of long integers representing the DNA sequence.
	 * @param length The length of the DNA sequence.
	 */
	public LongDnaString(long[] value, int length) {
		long[] newValue = new long[value.length];
		System.arraycopy(value, 0, newValue, 0, value.length);
		this.value = newValue;
		this.length = length;
	}

	/**
	 * Computes the bit mask for a range of bits from start to end.
	 *
	 * @param start The starting bit index.
	 * @param end   The ending bit index.
	 * @return The bit mask for the specified range of bits.
	 */
	public static long getBitMask(int start, int end) {
		return ((1L << (end - start)) - 1L) << start;
	}

	/**
	 * Counts the number of mismatches between two DNA sequences.
	 *
	 * @param a The first DNA sequence.
	 * @param b The second DNA sequence.
	 * @return The number of mismatches between the sequences.
	 */
	public static int countMismatches(LongDnaString a, LongDnaString b) {
		// edit Strings to have same length
		if (a.getLength() > b.getLength()) {
			b = b.getSubstring(0, a.getLength());
		} else if (b.length > a.length) {
			a = a.getSubstring(0, b.length);
		}
		int mismatches = 0;
		for (int i = 0; i < a.value.length; i++) {
			mismatches += Long.bitCount(countMismatchesSingleLongs(a.value[i], b.value[i]));
		}
		return mismatches;
	}

	/**
	 * calculates the mismatches between two longs,
	 * every mismatching base will be indicated by a single 1 in their startbit
	 *
	 * @param a The first long representing a DNA sequence.
	 * @param b The second long representing a DNA sequence.
	 * @return The number of mismatches between the sequences represented by the long
	 */
	public static long countMismatchesSingleLongs(long a, long b) {
		long differences = a ^ b;
		long firstByteDifference = differences & FIRST_BIT_OF_BASES;
		long secondByteDifference = differences & SECOND_BIT_OF_BASES;
		return (firstByteDifference) | (secondByteDifference >>> 1);
	}

	/**
	 * returns the length of this Dna String
	 *
	 * @return the number of bases saved in this string
	 */
	public int getLength() {
		return this.length;
	}


	/**
	 * Checks if this LongDnaString is equal to the given object
	 *
	 * @param obj The object to compare.
	 * @return true if the objects are equal, false otherwise
	 */
	@Override
	public boolean equals(Object obj) {
		return (obj instanceof LongDnaString dnaString)
				&& this.dnaEquals(dnaString);
	}


	public LongDnaString getComplement() {
		long[] complement = new long[this.value.length];

		int encodingArrayIndex = 0;
		for (int i = 0; i < this.length; i++) {
			// set int index according to the int we are in
			int intIndex = i % BASES_PER_ARRAY_ELEMENT;
			encodingArrayIndex = i / BASES_PER_ARRAY_ELEMENT;
			complement[encodingArrayIndex] |= (INT_TO_COMPLEMENT_INT[(int) this.getDnaAt(i)]) << (intIndex * 2);
		}

		return new LongDnaString(complement, this.length);
	}


	public LongDnaString getReverseComplement() {
		long[] reverseComplement = new long[this.value.length];

		int encodingArrayIndex = 0;
		for (int i = 0; i < this.length; i++) {
			// set int index according to the int we are in
			int intIndex = i % BASES_PER_ARRAY_ELEMENT;
			encodingArrayIndex = i / BASES_PER_ARRAY_ELEMENT;
			reverseComplement[encodingArrayIndex] |= (INT_TO_COMPLEMENT_INT[(int) this.getDnaAt((this.getLength() - i) - 1)]) << (intIndex * 2);
		}

		return new LongDnaString(reverseComplement, this.length);
	}


	public LongDnaString getSubstringWithReverseCoordinates(int start, int end) {
		int length = end - start;
		int substringStart = this.getLength() - end;
		return this.getSubstring(substringStart, substringStart + length);

	}


	/**
	 * Checks if the DNA sequence represented by this LongDnaString is equal to the DNA sequence represented by the given LongDnaString.
	 *
	 * @param other The LongDnaString representing the DNA sequence to compare.
	 * @return true if the sequences are equal, false otherwise.
	 */
	public boolean dnaEquals(LongDnaString other) {
		if (this.length == other.length) {
			for (int i = 0; i < this.value.length; i++) {
				if (this.value[i] != other.value[i]) {
					return false;
				}
			}
			return true;
		}
		return false;
	}

	/**
	 * Gets the nucleotide at the specified index in the DNA sequence
	 *
	 * @param index The index of the nucleotide.
	 * @return The nucleotide at the specified index.
	 */
	public long getDnaAt(int index) {
		int arrayIndex = index / BASES_PER_ARRAY_ELEMENT;
		int intIndex = (index % BASES_PER_ARRAY_ELEMENT) * 2;
		long positionBitmask = getBitMask(intIndex, intIndex + 2);
		return (this.value[arrayIndex] & positionBitmask) >>> intIndex;
	}

	/**
	 * Returns a subsequence of this LongDnaString from the specified start index (inclusive) to the specified end index (exclusive).
	 *
	 * @param start The start index of the subsequence.
	 * @param end   The end index of the subsequence.
	 * @return A LongDnaString representing the subsequence.
	 */
	public LongDnaString getSubstring(int start, int end) {
		int stringLength = end - start;
		int encodingSize = Math.ceilDiv(stringLength, BASES_PER_ARRAY_ELEMENT);
		long[] newValue = new long[encodingSize];

		// describes the current int in the value int[] from the original Sequence
		int oldArrayIndex = start / BASES_PER_ARRAY_ELEMENT;

		// every int of the original int[] is now split into two parts:
		// 1: from the given starting position mod BASES_PER_ARRAY_ELEMENT to the end of the int
		// 2: from the start of the int to the given starting position
		// those 2 parts together make up one int in the new array for the substring
		int intSplitIndex = (start % BASES_PER_ARRAY_ELEMENT) * 2;
		int newArrayIndex = 0;
		// now we fill the new array up until the last int
		if (intSplitIndex == 0) {
			// if the substring starts at multiple of BASES_PER_ARRAY_ELEMENT, no shifts are necessary
			while (newArrayIndex < encodingSize - 1) {
				newValue[newArrayIndex] = this.value[oldArrayIndex];
				oldArrayIndex++;
				newArrayIndex++;
			}
			// insertLastPart
			// calculate the end index by first making it inclusive 15 based with -1 and then % 15
			// next make it exclusive again by + 1
			// then go from base index to bit index
			int intEndIndex = (((end - 1) % BASES_PER_ARRAY_ELEMENT) + 1) * 2;
			long lastInsertionBitmask = getBitMask(0, intEndIndex);
			newValue[newArrayIndex] = this.value[oldArrayIndex] & lastInsertionBitmask;
		} else {
			int restShift = LAST_BIT - intSplitIndex;
			long restInsertionBitmask = getBitMask(0, intSplitIndex);
			while (newArrayIndex < encodingSize - 1) {
				// insert start of the current int in the new array
				long newLong = (this.value[oldArrayIndex]) >>> intSplitIndex;
				oldArrayIndex++;
				// insert next part to fill up the current int
				newLong |= (restInsertionBitmask & this.value[oldArrayIndex]) << restShift;
				// safe int
				newValue[newArrayIndex] = newLong;
				newArrayIndex++;
			}
			// fill up the last int of the new array
			int intEndIndex = (((end - 1) % BASES_PER_ARRAY_ELEMENT) + 1) * 2;
			// check if the end position is part of the first or the second step of filing up an array
			if (intEndIndex <= intSplitIndex) {
				long newLong = (this.value[oldArrayIndex]) >>> intSplitIndex;
				oldArrayIndex++;
				long lastInsertionBitmask = getBitMask(0, intEndIndex);
				newLong |= (lastInsertionBitmask & this.value[oldArrayIndex]) << restShift;
				newValue[newArrayIndex] = newLong;
			} else {
				long lastInsertionBitmask = getBitMask(intSplitIndex, intEndIndex);
				newValue[newArrayIndex] = (lastInsertionBitmask & this.value[oldArrayIndex]) >>> intSplitIndex;
			}
		}
		return new LongDnaString(newValue, stringLength);
	}


	public LongDnaString add(LongDnaString other) {
		int newLength = this.getLength() + other.getLength();
		int encodingSize = Math.ceilDiv(newLength, BASES_PER_ARRAY_ELEMENT);
		long[] newValue = new long[encodingSize];
		// copy old array
		System.arraycopy(this.value, 0, newValue, 0, this.value.length);
		// now we fill the new array up until the last long
		int newArrayIndex = this.length / BASES_PER_ARRAY_ELEMENT;
		int oldArrayIndex = 0;
		int restShift = (((this.getLength() - 1) % BASES_PER_ARRAY_ELEMENT) + 1) * 2;
		int intSplitIndex = LAST_BIT - restShift;
		if (intSplitIndex == 0) {
			// if the substring starts at multiple of BASES_PER_ARRAY_ELEMENT, no shifts are necessary
			while (newArrayIndex < encodingSize) {
				newValue[newArrayIndex] = other.value[oldArrayIndex];
				oldArrayIndex++;
				newArrayIndex++;
			}
		} else {
			long restInsertionBitmask = getBitMask(0, intSplitIndex);
			// insert first part to be done with first array
			long newLong = newValue[newArrayIndex] | ((restInsertionBitmask & other.value[oldArrayIndex]) << restShift);
			// safe int
			newValue[newArrayIndex] = newLong;
			newArrayIndex++;
			while (newArrayIndex < encodingSize - 1) {

				// insert start of the current int in the new array
				newLong = (other.value[oldArrayIndex]) >>> intSplitIndex;
				oldArrayIndex++;
				// insert next part to fill up the current int
				newLong |= (restInsertionBitmask & other.value[oldArrayIndex]) << restShift;
				// safe int
				newValue[newArrayIndex] = newLong;
				newArrayIndex++;
			}
			if (newArrayIndex == encodingSize - 1) {
				// fill up the last int of the new array
				int intEndIndex = (((other.getLength() - 1) % BASES_PER_ARRAY_ELEMENT) + 1) * 2;
				// check if the end position is part of the first or the second step of filing up an array
				if (intEndIndex <= intSplitIndex) {
					newLong = (other.value[oldArrayIndex]) >>> intSplitIndex;
					oldArrayIndex++;
					long lastInsertionBitmask = getBitMask(0, intEndIndex);
					newLong |= (lastInsertionBitmask & other.value[oldArrayIndex]) << restShift;
					newValue[newArrayIndex] = newLong;
				} else {
					long lastInsertionBitmask = getBitMask(intSplitIndex, intEndIndex);
					newValue[newArrayIndex] = (lastInsertionBitmask & other.value[oldArrayIndex]) >>> intSplitIndex;
				}
			}

		}
		return new LongDnaString(newValue, newLength);
	}

	/**
	 * Returns the string representation of this LongDnaString
	 *
	 * @return The string representation of the DNA sequence
	 */
	public String toString() {
		StringBuilder sb = new StringBuilder();
		for (int i = 0; i < this.length; i++) {
			long currentBase = (this.getDnaAt(i));
			sb.append(INT_TO_CHAR[(int) currentBase]);
		}
		return sb.toString();
	}


	public LongDnaStringMismatchSaver getMismatches(LongDnaString other) {
		long[] mismatches = new long[this.value.length];
		for (int i = 0; i < this.value.length; i++) {
			mismatches[i] = countMismatchesSingleLongs(this.value[i], other.value[i]);
		}
		return new LongDnaStringMismatchSaver(mismatches, this.length);
	}

	public LongDnaStringMismatchSaver getEmptyMismatchSaver() {
		long[] mismatches = new long[this.value.length];
		return new LongDnaStringMismatchSaver(mismatches, 0, this.length);

	}


	public int hashCode() {
		return (int) (POS_INT_BITMASK & this.value[0]);
	}
}

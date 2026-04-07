package ru.biosoft.mutationeffect.data.sequence;

import ru.biosoft.mutationeffect.data.Interval;

public interface Sequence {
	String name();
	int length();
	//pos is zero based
	byte get(int pos);
	
	public default boolean isRevComp() { return false; }
	
	public default byte[] getBytes()
	{
		byte[] data = new byte[length()];
		for(int i = 0; i < data.length; i++)
			data[i] = get(i);
		return data;
	}
	
	public default SubSequence subseq(Interval region)
	{
		return new SubSequence(this, region);
	}
	
	public default void checkBounds(int pos)
	{
		if(pos < 0 || pos >= length())
			throw new SequenceIndexOutOfBoundsException(pos, length());
	}
}

package ru.biosoft.mutationeffect.data.sequence;


public class SequenceIndexOutOfBoundsException extends IndexOutOfBoundsException{

	private static final long serialVersionUID = 1L;

	public SequenceIndexOutOfBoundsException(int index, int sequenceLength)
	{
		super("index="+index+" but seq.length="+sequenceLength);
	}
}

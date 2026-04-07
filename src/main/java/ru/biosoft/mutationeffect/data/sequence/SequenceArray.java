package ru.biosoft.mutationeffect.data.sequence;

public class SequenceArray implements Sequence {
	
	private byte[] data;
	private String name;
	public SequenceArray(String name, byte[] data)
	{
		this.data = data;
		this.name = name;
	}
	
	public SequenceArray(Sequence source)
	{
		this.name = source.name();
		this.data = source.getBytes();
	}

	@Override
	public String name() {
		return name;
	}

	@Override
	public int length() {
		return data.length;
	}

	@Override
	public byte get(int pos) {
		checkBounds(pos);
		return data[pos];
	}
	
	
	@Override
	public byte[] getBytes() {
		return data;
	}

}
